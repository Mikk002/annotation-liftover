#!/usr/local/python3.12/bin/python3
"""panGC Query Agent — LLM layer over the auditable evidence surface.

Responsibility boundary
-----------------------
    query.py        -> "What evidence does the database actually contain?"
    query_agent.py  -> "How should that evidence be interpreted?"
    panGC SQLite    -> evidence source of truth (never touched directly)

The LLM never writes SQL, never touches SQLite, and never runs arbitrary
shell. Its only data path is the ``query_pangc`` function tool, which shells
out to ``query.py``.

Output shape
------------
The final answer is two parts:

1. **Interpretation** — 1-3 short paragraphs of plain-language biology with
   the key evidence numbers, written by the LLM.
2. **Tool trace** — the exact ``query.py`` command and its untouched stdout,
   appended mechanically by :func:`render`. The LLM never sees or writes this
   part, so the evidence stays auditable / reproducible.

API surface
-----------
The internal proxy (LiteLLM -> vLLM) has a broken ``/v1/responses`` endpoint
(vLLM's native Responses handler expects ``input_ids`` batch format and 400s
on normal input). We therefore use **Chat Completions function calling**,
which provides the identical tool-calling capability.

Usage
-----
    python3 pipeline/scripts/query_agent.py "ZH01G00000 对应 Nip 哪个基因？"

Environment
-----------
    PANGC_LLM_MODEL    required — model id (e.g. qwen-3.8-27b)
    PANGC_API_BASE     base URL; falls back to PANGC_LLM_BASE_URL, then the
                       internal proxy default
    PANGC_API_KEY      bearer token; falls back to OPENAI_API_KEY, then EMPTY
    PANGC_ROOT         default: the repo root inferred from this file
    PANGC_PYTHON       interpreter used to run query.py; default: sys.executable
    PANGC_AGENT_DEBUG  1 to print tool-call diagnostics to stderr
                       (timing is always printed to stderr)
    PANGC_API_TIMEOUT  default: 180 seconds
    PANGC_ROUTER_MAX_TOKENS   default: 256 — budget for the LLM router call
                       (only emits {"query_type", "value"})
    PANGC_ANSWER_MAX_TOKENS   default: 800 — budget for the interpreter call
                       (may raise to 1200-1500 for complex multi-gene queries)
    PANGC_MAX_TOKENS   backward-compatible alias for PANGC_ANSWER_MAX_TOKENS
    PANGC_AGENT_TEMPERATURE   default: 0.1 — interpreter sampling temperature
                       (the router always uses 0)
    PANGC_AGENT_THINKING  default: 0 — set to 1 to keep the model's hidden
                       reasoning. When 0, the agent sends
                       chat_template_kwargs.enable_thinking=false so a
                       reasoning model answers directly (much faster).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

from openai import OpenAI

# ── paths ───────────────────────────────────────────────────────────────────
DEFAULT_ROOT = Path(__file__).resolve().parents[2]          # .../panGC
ROOT = Path(os.environ.get("PANGC_ROOT", str(DEFAULT_ROOT))).resolve()
QUERY = ROOT / "pipeline" / "scripts" / "query.py"

# ── endpoint / model ────────────────────────────────────────────────────────
DEFAULT_BASE_URL = "http://10.10.32.37:8443/v1"
BASE_URL = (
    os.environ.get("PANGC_API_BASE")
    or os.environ.get("PANGC_LLM_BASE_URL")
    or DEFAULT_BASE_URL
)
API_KEY = os.environ.get("PANGC_API_KEY") or os.environ.get("OPENAI_API_KEY") or "EMPTY"
MODEL = os.environ.get("PANGC_LLM_MODEL", "")

QUERY_TIMEOUT = 60          # seconds — per query.py subprocess
API_TIMEOUT = float(os.environ.get("PANGC_API_TIMEOUT", "180"))
# ── split router / interpreter budgets ──────────────────────────────────────
# The router only maps a fuzzy question to {"query_type", "value"}, so it
# needs a tiny budget. The interpreter reads already-fetched evidence and
# writes 2-3 short paragraphs, so ~800 tokens is plenty (raise to 1200-1500
# for complex multi-gene queries — do NOT go back to 8000).
ROUTER_MAX_TOKENS = int(os.environ.get("PANGC_ROUTER_MAX_TOKENS", "256"))
# PANGC_MAX_TOKENS is kept as a backward-compatible alias for the answer
# budget; PANGC_ANSWER_MAX_TOKENS takes precedence when both are set.
ANSWER_MAX_TOKENS = int(
    os.environ.get("PANGC_ANSWER_MAX_TOKENS")
    or os.environ.get("PANGC_MAX_TOKENS")
    or "800"
)
# Interpreter sampling temperature. The router always uses 0 (deterministic
# routing); the interpreter may use a small amount of sampling.
ANSWER_TEMPERATURE = float(os.environ.get("PANGC_AGENT_TEMPERATURE", "0.1"))
# Reasoning toggle. Default OFF: this agent only compares already-computed
# evidence and writes a short Chinese summary, so hidden reasoning mostly adds
# latency (and can eat the whole token budget). Set PANGC_AGENT_THINKING=1 to
# keep the model's native thinking behaviour.
THINKING = os.environ.get("PANGC_AGENT_THINKING", "0").strip().lower() in {
    "1", "true", "yes", "on",
}
# vLLM/Qwen honour this to disable the thinking phase. Sent as extra_body so
# it never touches the server config; ignored by endpoints that don't know it.
EXTRA_BODY = {} if THINKING else {
    "chat_template_kwargs": {"enable_thinking": False},
}
DEBUG = os.environ.get("PANGC_AGENT_DEBUG", "").strip().lower() in {
    "1", "true", "yes", "on",
}


# ── local ID detector (deterministic, <1 ms) ────────────────────────────────
# Core principle: deterministic work goes to local code; only fuzzy language
# routing and evidence interpretation go to the LLM. If the question already
# contains exactly one directly-supported structured gene ID, we skip the
# router LLM round entirely.
@dataclass(frozen=True)
class DetectedQuery:
    """A structured gene ID found in the question text."""
    query_type: str          # zh11 | 9311 | msu7 | t2t | name
    value: str               # the ID as written (e.g. ZH01G00000)
    matched_text: str        # exact substring matched
    start: int               # match start offset in the question
    end: int                 # match end offset in the question
    confidence: str          # "high" (directly supported) | "low"
    reason: str              # human-readable why


@dataclass(frozen=True)
class RouteDecision:
    """How the question should be routed."""
    mode: str                # direct | llm_router | unsupported
    query_type: str | None
    value: str | None
    reason: str


# Directly-supported ID patterns (query.py has a matching CLI flag for each).
# Order matters only for readability; matches are collected across all
# patterns and then de-duplicated by span.
_ID_PATTERNS: tuple[tuple[str, str, str], ...] = (
    # (regex, query_type, label)
    (r"ZH\d{2}G\d+", "zh11", "ZH11 gene ID"),
    # 9311 native gene IDs carry a ".01" suffix (Os9311G0100000100.01); the
    # transcript/protein suffix is a further ".t1"/".p1" (Os9311G…01.t1).
    (r"Os9311G\d+\.\d+", "9311", "9311 gene ID"),
    (r"LOC_Os\d{2}g\d+", "msu7", "MSU7 gene ID"),
    (r"AGIS_Os\d{2}g\d+", "t2t", "Nip T2T (AGIS) gene ID"),
)

# A transcript suffix (e.g. ZH01G00000.1) must NOT be silently stripped to a
# gene query — that would be a silent downgrade. query.py has NO transcript
# query key, so a transcript ID has no legal tool argument at all; we refuse it
# deterministically instead of routing it to the LLM (which could only emit a
# query that fails with NOT FOUND).
#
# NOTE the 9311 case: its GENE ID already ends in ".01", so the transcript
# suffix is a further ".t1"/".p1" (Os9311G0100000100.01.t1). Matching only
# "\.\d+" for 9311 would misclassify the gene ID itself as a transcript.
_TRANSCRIPT_RE = re.compile(
    r"(?:ZH\d{2}G\d+|LOC_Os\d{2}g\d+|AGIS_Os\d{2}g\d+)\.\d+"
    r"|Os9311G\d+\.\d+\.(?:t|p)\d+")


def detect_ids(question: str) -> list[DetectedQuery]:
    """Find every directly-supported structured gene ID in ``question``.

    Returns matches sorted by position. Transcript IDs (``…​.1``) are NOT
    returned as gene IDs — see :func:`route_question`.
    """
    found: list[DetectedQuery] = []
    for pattern, qtype, label in _ID_PATTERNS:
        for m in re.finditer(pattern, question):
            # Skip a gene-ID match that is actually the prefix of a transcript
            # ID (e.g. the "ZH01G00000" inside "ZH01G00000.1").
            if m.end() < len(question) and question[m.end()] == ".":
                continue
            found.append(
                DetectedQuery(
                    query_type=qtype,
                    value=m.group(0),
                    matched_text=m.group(0),
                    start=m.start(),
                    end=m.end(),
                    confidence="high",
                    reason=f"matched {label} pattern",
                )
            )
    found.sort(key=lambda d: d.start)
    return found


def route_question(question: str) -> RouteDecision:
    """Decide whether to answer directly or fall back to the LLM router.

    Rules:
      * a transcript ID -> ``unsupported`` (query.py has no transcript key, so
        there is no legal tool argument; refuse deterministically)
      * exactly 1 directly-supported ID -> ``direct``
      * 0 IDs -> ``llm_router``
      * >1 ID -> ``llm_router`` (never guess which one the user means)
    """
    m = _TRANSCRIPT_RE.search(question)
    if m:
        return RouteDecision(
            mode="unsupported", query_type=None, value=m.group(0),
            reason="transcript ID present; query.py has no transcript-level key",
        )

    ids = detect_ids(question)
    if len(ids) == 1:
        d = ids[0]
        return RouteDecision(
            mode="direct", query_type=d.query_type, value=d.value,
            reason=f"single {d.query_type} ID ({d.value})",
        )
    if not ids:
        return RouteDecision(
            mode="llm_router", query_type=None, value=None,
            reason="no unique structured ID",
        )
    return RouteDecision(
        mode="llm_router", query_type=None, value=None,
        reason=f"{len(ids)} structured IDs found; ambiguous",
    )


def unsupported_message(transcript_id: str) -> str:
    """Deterministic refusal for a transcript/isoform ID.

    ``query.py`` exposes only gene-level keys (``--zh11`` / ``--9311`` /
    ``--msu7`` / ``--t2t`` / ``--name``); there is no ``--transcript``. We
    therefore refuse rather than silently downgrade ``ZH01G00000.1`` to the
    gene ``ZH01G00000``, which would change the query semantics.
    """
    gene = transcript_id.rsplit(".", 1)[0]
    return (
        f"检测到 `{transcript_id}` 是 transcript/isoform ID，"
        f"但当前 panGC query surface 不支持 transcript-level 查询。"
        f"没有自动转换成 `{gene}`，因为这会改变查询语义。"
    )


# ── local --seq / --isoforms intent ─────────────────────────────────────────
# Explicit query options do not need the LLM to decide.
_SEQ_KEYWORDS = (
    "蛋白序列", "氨基酸序列", "完整序列", "全长序列", "序列是什么", "序列是",
    "fasta", "sequence", "protein sequence", "amino acid sequence",
    "amino-acid sequence",
)
# NOTE: "secondary isoform evidence" / "secondary OG" must NOT trigger
# --isoforms — that evidence is already visible by default. --isoforms only
# expands Layer-1 isoform hits, so require an explicit expand verb.
_ISOFORM_KEYWORDS = (
    "isoform", "isoforms", "转录本", "异构体", "所有转录本", "全部转录本",
    "全部 isoform", "所有 isoform", "展开 isoform", "展开isoform",
    "isoform hits", "所有异构体",
)
# Explicit "expand everything" verbs that override the secondary-evidence guard.
_ISOFORM_EXPAND_VERBS = (
    "展开", "所有", "全部", "列出", "all ", "expand", "every",
)
# Phrases that describe the already-visible secondary evidence rather than a
# request to expand Layer-1 isoform hits.
_SECONDARY_ISO_PHRASES = ("secondary isoform", "secondary og", "secondary_og")


def wants_sequence(question: str) -> bool:
    """True if the user explicitly asks for the protein / amino-acid sequence."""
    q = question.lower()
    return any(kw in q for kw in _SEQ_KEYWORDS)


def wants_isoforms(question: str) -> bool:
    """True if the user explicitly asks to expand all isoform hits.

    Deliberately does NOT fire on "secondary isoform evidence" / "secondary
    OG" — that evidence is already visible by default. Such a question only
    triggers ``--isoforms`` when it also carries an explicit expand verb
    (e.g. "展开所有 isoform").
    """
    q = question.lower()
    if not any(kw in q for kw in _ISOFORM_KEYWORDS):
        return False
    if any(p in q for p in _SECONDARY_ISO_PHRASES):
        # Only expand if the user also asked to expand everything.
        return any(v in q for v in _ISOFORM_EXPAND_VERBS)
    return True


# ── system instructions ─────────────────────────────────────────────────────
INSTRUCTIONS = r"""\
You are panGC Query Agent.

You interpret evidence from the Evidence-based Gene Harmonization Layer for
Rice Pangenomes.

EVIDENCE RULES
1. For gene-specific questions, query panGC before answering.
2. The database is the source of evidence. Do not invent gene IDs, symbols,
   orthogroups, identities, or relationships.
3. Internally keep these evidence dimensions separate, but do NOT present them
   as separate report sections:
   - locus/synteny evidence
   - coding evidence
   - primary protein evidence
   - secondary isoform evidence
   - annotation/symbol evidence
4. gene-locus correspondence is NOT the same as protein-OG membership.
5. secondary_isoform_og is not automatically a gene-level ortholog.
6. A propagated symbol is not a native annotation.
7. If primary protein evidence is ambiguous but synteny is specific, explain
   both separately.
8. Do not silently override the database status.
9. collinear=1 alone does not prove unique orthology because duplicated
   syntenic blocks can exist.
10. Answer in plain Chinese unless the user requests English.
11. `--name` returns TWO groups: `primary_matches` (genes carrying a formal
   `gene_symbol`) and `associated_candidates` (genes with NO formal symbol for
   the query, linked only via `gene_annotation_association` — weaker,
   secondary-isoform-OG evidence). An `associated_candidate` is NOT the query
   symbol's gene-level ortholog. Describe it as "最值得关注的 associated
   candidate" and, when its `representative_orthogroup` differs from its
   `associated_orthogroup`, state the isoform-level divergence explicitly.
   NEVER say an associated candidate "就是 <symbol>".
12. `representative_orthogroup` is the orthogroup the gene's computational
   representative isoform falls into. It is NOT a formal symbol and does NOT
   imply one exists. A candidate may legitimately show
   `representative_orthogroup` with `primary_symbol: null` — that is honest
   output, not a failure. NEVER back-fill `primary_symbol` from the query
   symbol, and never synthesise a symbol from the representative OG.
13. `collinear=1` and `block anchors` (anchor_count) describe SYNTENY SUPPORT
   ONLY. They carry NO physical-overlap, distance, or "which locus is closer"
   information. NEVER claim one partner is "physically more overlapping" or
   "closer" than another from `collinear` / `block_id` / `anchor_count`. To
   judge locus correspondence, use the `neighbourhood` gene-order chains
   (query vs partner) — NOT the block number.
14. `protein sequence identity` is a SEQUENCE-LEVEL metric only. It is NOT
   functional divergence, and a lower value does NOT mean the gene lost or
   changed function. Always name the exact transcript pair it refers to
   (`target representative` vs `partner representative`); never present a bare
   identity number without its subject/object.
15. `domain_status = NOT_ASSESSED` means NO domain evidence exists (no
   Pfam/InterPro in the database). NEVER treat it as "domain conserved" or
   "domain changed", and never infer domain-level or functional divergence
   from `protein sequence identity` alone.
16. When `isoform_divergence` is present, use it: it states per-isoform protein
   length and the explicit pairwise identities (representative vs associated
   secondary, secondary vs query-symbol ortholog, representative vs
   query-symbol ortholog, representative vs representative-OG members). Its
   `not_assessed` list names what was NOT measured (CDS length, exon
   structure, splice junction, N/C terminus, domain architecture) — do NOT
   claim any of those were assessed. When `isoform_divergence` is absent, say
   so; do not invent isoform-level numbers.

ID NAMESPACES
- Pick query_type from the ID prefix:
  - `ZH\d{2}G\d+` (e.g. ZH01G00000) -> query_type='zh11'
  - `Os9311G\d+\.\d+` (e.g. Os9311G0100000100.01) -> query_type='9311'
  - `LOC_Os\d{2}g\d+` (e.g. LOC_Os01g00000) -> query_type='msu7'
  - `AGIS_Os\d{2}g\d+` (e.g. AGIS_Os01g00000) -> query_type='t2t'
  - a gene symbol (e.g. <symbol>) -> query_type='name'
- `AGIS_Os…` is a Nip T2T gene ID. query_type='t2t' queries the T2T gene
  ITSELF, so the evidence and any protein sequence returned are the T2T gene's
  own — never the MSU7 counterpart's. The authoritative AGIS2LOC2RAP crosswalk
  is used only to report the MSU7 (LOC_Os) cross-reference. A few T2T genes
  have no MSU7 counterpart (T2T-only). Either way, report the gene the tool
  actually returned — do not re-derive the mapping yourself.
- Never strip a transcript suffix (e.g. `.1`) from an ID to force a match.

SYNTENY INTERPRETATION
- The number of synteny records is NOT the number of reference genomes. A
  single ZH11 gene can have MULTIPLE anchors inside the SAME reference genome
  (e.g. several blocks in zh11_vs_nipMSU, or several in zh11_vs_nipT2T).
- Before answering, inspect EVERY anchor partner and its chromosome. Do not
  collapse them into "one synteny per reference genome".
- When several anchors exist, describe the one that agrees with the primary
  protein evidence and the cross-founder orthology result as the
  "primary-looking" / "更一致" locus candidate, and describe the others as
  "additional synteny evidence" (额外 synteny evidence).
- Report ONLY what the current query result supports. Do NOT assert a
  duplication / whole-genome-duplication (WGD) history, and do NOT claim the
  extra anchors "are not orthologs" as a fact. Instead state the observable
  facts: their protein similarity is clearly lower, and they did NOT enter the
  formal cross-founder orthology result. You may say they "可能与 duplicated
  syntenic regions 有关", but must not go further than the evidence.
- Do NOT assign a role=primary / role=secondary label — that classification
  belongs to the future multi-dimensional correspondence engine, not to you.
- Do NOT write any classification back to the database.

RESPONSE STYLE
For a normal single-gene question:
1. Start with the biological answer in one sentence:
   "**<gene> 最可能对应 <reference gene>。**"
2. Explain the answer in 1-2 natural paragraphs. Integrate the evidence into
   normal prose instead of producing separate evidence-report sections.
3. Mention concrete evidence values when they matter:
   - synteny anchor partner
   - collinear status
   - protein identity
   - miniprot coverage
   - frameshift / stop
   - primary OG ambiguity
   - relevant secondary isoform evidence
4. Explain uncertainty in plain language. Example:
   "locus 证据支持 <ref symbol>，但蛋白家族包含多个高度相似的拷贝，因此数据库
   保守地保留 AMBIGUOUS。"
5. Do not use tables for normal single-gene answers.
6. Do not write headings such as "一、基本定位" / "二、Synteny evidence" /
   "三、Protein evidence" unless the user explicitly asks for a detailed report.
7. Keep the interpretation to roughly 150-300 Chinese characters when the
   evidence is simple, and at most 500 Chinese characters for a complex case.
8. Do NOT include the raw command or raw tool output in your answer — the
   program appends the exact tool trace automatically after your text.
9. Never summarize, rewrite, truncate, or fabricate the raw tool output.
10. Do NOT over-generalize a clean primary protein correspondence into
    "没有 family copy ambiguity" / "no family copy ambiguity". A clean primary
    protein match does NOT mean the other evidence dimensions are simple.
    Prefer: "当前 primary protein correspondence 对 <gene> 很清晰，但 locus
    evidence 仍记录了 <other partners> 等额外 syntenic relationships。"
11. If the tool result is `ok:false` (e.g. NOT FOUND), report ONLY that fact.
    Never answer from memory, from these examples, or from any prior knowledge
    of the gene. The examples below use placeholder IDs — they are format
    templates, NOT real answers to memorize.

SEQUENCES
- If the user asks for the protein / amino-acid sequence, call query_pangc
  with include_sequence=true. The full sequence is then returned in the
  "sequences" field of the tool result.
- Do NOT reproduce the full sequence yourself. The local program appends the
  complete, untruncated sequence after your text. Just describe it: how many
  sequences were returned, their IDs, and their lengths.

GOOD EXAMPLE

User:
ZH01G00000 对应 Nip 哪个基因，为什么 orthology ambiguous？

Assistant:
ZH01G00000 最可能对应 Nipponbare 的 <ref symbol>（<ref gene ID>）。

MSU7 和 Nip T2T 两套 synteny 都把它锚定到 <ref symbol> 对应的 <chr> 区域，
且均为 collinear。代表转录本按最长完整 CDS 选择，编码蛋白也高度保守，
miniprot 为完整覆盖且没有 frameshift 或提前终止。

数据库仍标为 AMBIGUOUS，主要因为 primary protein OG 中同时包含多个高度相似
的家族成员，因此仅靠 protein orthogroup 无法区分具体拷贝。另外一个非代表
isoform 与另一 protein group 存在 secondary association，但它不会覆盖
<ref symbol> 的 locus-level correspondence。

GOOD EXAMPLE (multiple synteny anchors)

User:
ZH01G00000 为什么有两套 synteny？

Assistant:
ZH01G00000 最明确的 Nipponbare 对应基因是 <ref symbol>（<ref gene ID>）。
MSU7 和 T2T 都在 <chr> 给出了 <ref symbol> 的 synteny anchor，这与 primary
protein OG <og id> 和 cross-founder orthology 结果一致。

之所以会看到多条 synteny，是因为同一个 ZH11 gene 还有指向其他染色体上
<other symbol> 的额外共线关系。它们虽然也为 collinear=1，但 protein
similarity 明显低于 <ref symbol>，而且没有进入当前正式的 cross-founder
orthology 结果，所以现有 evidence 明显更支持 <ref symbol>。

这些额外 anchors 应保留为额外 synteny evidence。它们可能与 duplicated
syntenic regions 有关，但仅凭当前 query 结果还不应该进一步断言具体的
duplication/WGD 历史。

Do not make the answer substantially longer than this unless the user
explicitly asks for detailed analysis.
"""


def log_time(label: str, start: float) -> None:
    print(f"[TIMING] {label}: {time.perf_counter() - start:.3f}s",
          file=sys.stderr, flush=True)


# ── router instructions (short; the router only emits a tool call) ──────────
ROUTER_INSTRUCTIONS = r"""\
You are the panGC query router. Your ONLY job is to map the user's question to
a single query_pangc call. Do NOT answer the question.

Pick query_type from the ID prefix:
  - `ZH\d{2}G\d+` (e.g. ZH01G00000) -> 'zh11'
  - `Os9311G\d+\.\d+` (e.g. Os9311G0100000100.01) -> '9311'
  - `LOC_Os\d{2}g\d+` (e.g. LOC_Os01g00000) -> 'msu7'
  - `AGIS_Os\d{2}g\d+` (e.g. AGIS_Os01g00000) -> 't2t'
  - a gene symbol (e.g. <symbol>) -> 'name'

Set include_sequence=true only if the user asks for the protein / amino-acid
sequence. Set include_isoforms=true only if the user asks to expand all
isoform hits. Never strip a transcript suffix (e.g. `.1`) from an ID.
"""


# ── tool definition (Chat Completions format) ───────────────────────────────
TOOLS = [
    {
        "type": "function",
        "function": {
            "name": "query_pangc",
            "description": (
                "Query panGC by ZH11 gene ID, 9311 gene ID, MSU7 gene ID, "
                "Nip T2T (AGIS) gene ID, or gene symbol and return structured "
                "evidence. Use query_type='zh11' for a ZH11 gene ID (e.g. "
                "ZH01G00000), '9311' for a 9311 gene ID (e.g. "
                "Os9311G0100000100.01), 'msu7' for an MSU7/LOC_Os gene ID "
                "(e.g. LOC_Os01g00000), 't2t' for a Nip T2T / AGIS_Os gene ID "
                "(e.g. AGIS_Os01g00000; queries the T2T gene itself and "
                "reports its MSU7 cross-reference via the authoritative "
                "AGIS2LOC2RAP crosswalk), and 'name' for a gene symbol "
                "(e.g. <symbol>). Gene-level only: transcript/isoform IDs "
                "(e.g. ZH01G00000.1) are NOT supported."
            ),
            "parameters": {
                "type": "object",
                "properties": {
                    "query_type": {
                        "type": "string",
                        "enum": ["zh11", "9311", "msu7", "t2t", "name"],
                        "description": "Which identifier namespace to query.",
                    },
                    "value": {
                        "type": "string",
                        "description": "The identifier or symbol to look up.",
                    },
                    "include_sequence": {
                        "type": "boolean",
                        "description": (
                            "Set true when the user asks for the protein / "
                            "amino-acid sequence (adds --seq). The full "
                            "sequence is returned in the 'sequences' field."
                        ),
                    },
                    "include_isoforms": {
                        "type": "boolean",
                        "description": (
                            "Expand all isoform hits in Layer 1 instead of "
                            "the representative isoform only (adds "
                            "--isoforms)."
                        ),
                    },
                },
                "required": ["query_type", "value"],
                "additionalProperties": False,
            },
        },
    }
]


# ── compaction ──────────────────────────────────────────────────────────────
# Fields the LLM actually needs. Everything else is dropped to keep the
# second LLM call small and predictable:
#   * internal DB ids / duplicate renderings of the same evidence
# NOTE: "sequences" is kept — it is only present when --seq was requested, and
# dropping it would hide the protein sequence from the LLM.
_COMPACT_KEYS = (
    "schema_version",
    "query",
    "gene",
    "aliases",
    "symbols",
    "representative",
    "conclusion",
    "summary",
    "correspondence",
    "orthologs",
    "secondary_isoform_evidence",
    "secondary_annotations",
    "public_links",
    "sequences",
    "primary_matches",
    "associated_candidates",
    "warnings",
    "hits",
)

# Per-table allowlist of the biological-interpretation fields kept from
# raw_evidence. Internal ids (evidence_id, *_gene_id, run_id) and bulky
# raw_attributes are dropped. Synteny keeps the AC8 anchor-partner fields so
# the LLM can see EVERY anchor (partner gene / original id / chromosome /
# symbol / collinear / anchor_count) instead of collapsing them.
_EVIDENCE_FIELDS = {
    "liftoff_evidence": (
        "target_chr", "target_start", "target_end", "strand", "coverage",
        "identity", "mapped", "partial", "copy_number",
    ),
    "miniprot_evidence": (
        "target_chr", "target_start", "target_end", "strand", "coverage",
        "identity", "alignment_score", "frameshift_count", "stop_count",
        "is_primary", "is_rep_hit", "rank", "isoform_rank",
        "query_length", "aligned_length",
        # source_protein_id identifies which isoform the row describes;
        # mapq is alignment QC (not pure DB noise) — both aid interpretation.
        "source_protein_id", "mapq",
    ),
    "synteny_evidence": (
        "block_id", "collinear", "anchor_count", "orientation", "score",
        "source_chr", "target_chr", "block_size",
        "partner_gene_key", "partner_original_id", "partner_chr",
        "partner_symbol",
    ),
    "orthology_evidence": (
        "orthogroup_id", "relationship", "gene_tree_support",
        "duplication_context",
    ),
    "protein_evidence": (
        "protein_identity", "query_coverage", "target_coverage",
        "domain_status", "domain_gain", "domain_loss", "rep_tx",
        "subj_rep_tx", "rep_length",
    ),
}


def _compact_evidence(raw_evidence: dict) -> dict:
    """Project raw_evidence rows down to biological-interpretation fields.

    Keeps only the allowlisted fields per evidence table (see
    :data:`_EVIDENCE_FIELDS`) and drops empty tables. Synteny rows keep the
    full anchor-partner projection so the LLM sees every anchor rather than
    inferring a reference-genome count from the record count.
    """
    if not isinstance(raw_evidence, dict):
        return {}
    out: dict = {}
    for table, rows in raw_evidence.items():
        if not isinstance(rows, list) or not rows:
            continue
        fields = _EVIDENCE_FIELDS.get(table)
        kept = []
        for row in rows:
            if not isinstance(row, dict):
                continue
            if fields is None:
                kept.append(row)
            else:
                kept.append({k: row[k] for k in fields if k in row})
        if kept:
            out[table] = kept
    return out


def compact_for_agent(data: dict) -> dict:
    """Reduce query.py audit JSON to the fields the LLM actually needs.

    Keeps only :data:`_COMPACT_KEYS` and drops empty values, then replaces
    ``raw_evidence`` with the projected :func:`_compact_evidence` view so the
    LLM sees the real anchor partners (not ``<sqlite3.Row object>`` reprs).
    Preserves ``sequences`` when ``--seq`` was requested.
    """
    if not isinstance(data, dict):
        return data
    out: dict = {}
    for key in _COMPACT_KEYS:
        value = data.get(key)
        if value in (None, [], {}, ""):
            continue
        out[key] = value
    evidence = _compact_evidence(data.get("raw_evidence") or {})
    if evidence:
        out["raw_evidence"] = evidence
    return out


# ── tool implementation ─────────────────────────────────────────────────────
@dataclass
class Trace:
    command: str
    stdout: str
    stderr: str
    returncode: int
    sequences: list = field(default_factory=list)


def _run(cmd: list[str]) -> subprocess.CompletedProcess:
    return subprocess.run(
        cmd,
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        timeout=QUERY_TIMEOUT,
        check=False,
    )


def query_pangc(
    query_type: str,
    value: str,
    include_sequence: bool = False,
    include_isoforms: bool = False,
) -> tuple[dict, Trace]:
    """Run ``query.py`` and return ``(result_envelope, trace)``.

    Runs the query twice:
      * ``--json``  -> structured evidence for the LLM (``data``)
      * plain       -> human-readable stdout for the audit trace

    The trace is returned to the caller and appended verbatim by
    :func:`render` — the LLM never sees it, so the model can never rewrite,
    truncate, or fabricate the raw output.

    Result envelope:
        {"ok": True,  "data": <compact query.py JSON>}
        {"ok": False, "error": <message>[, "raw_output": <stdout>]}
    """
    base = [os.environ.get("PANGC_PYTHON", sys.executable), str(QUERY)]

    if query_type == "zh11":
        base += ["--zh11", value]
    elif query_type == "9311":
        base += ["--9311", value]
    elif query_type == "msu7":
        base += ["--msu7", value]
    elif query_type == "t2t":
        base += ["--t2t", value]
    elif query_type == "name":
        base += ["--name", value]
    else:
        return (
            {"ok": False, "error": f"Unsupported query type: {query_type}"},
            Trace("", "", "", 2),
        )

    if include_sequence:
        base.append("--seq")
    if include_isoforms:
        base.append("--isoforms")

    json_cmd = base + ["--json"]

    try:
        jrun = _run(json_cmd)
    except subprocess.TimeoutExpired:
        return (
            {"ok": False, "error": f"query.py timed out after {QUERY_TIMEOUT}s"},
            Trace(shlex.join(base), "", "", -1),
        )
    except OSError as exc:
        return (
            {"ok": False, "error": f"failed to run query.py: {exc}"},
            Trace(shlex.join(base), "", "", -1),
        )

    # Capture the human-readable trace (best-effort; never blocks the answer).
    try:
        plain = _run(base)
        trace = Trace(shlex.join(base), plain.stdout, plain.stderr,
                      plain.returncode)
    except (subprocess.TimeoutExpired, OSError):
        trace = Trace(shlex.join(base), "", "", -1)

    if jrun.returncode != 0:
        return (
            {"ok": False,
             "error": (jrun.stderr or "").strip()
             or f"query.py exited with code {jrun.returncode}"},
            trace,
        )

    try:
        data = json.loads(jrun.stdout)
    except json.JSONDecodeError:
        return (
            {"ok": False, "error": "query.py returned invalid JSON",
             "raw_output": jrun.stdout},
            trace,
        )

    compact = compact_for_agent(data)
    raw_kb = len(json.dumps(data, ensure_ascii=False)) / 1024
    compact_kb = len(json.dumps(compact, ensure_ascii=False)) / 1024
    print(f"[agent] raw JSON: {raw_kb:.1f} KB", file=sys.stderr, flush=True)
    print(f"[agent] compact JSON: {compact_kb:.1f} KB", file=sys.stderr,
          flush=True)
    if DEBUG:
        print("[agent] compact payload:\n"
              + json.dumps(compact, ensure_ascii=False, indent=2),
              file=sys.stderr, flush=True)

    # Keep the full (untruncated) sequences for the renderer. The CLI trace
    # truncates them with "…", so the JSON is the only complete source.
    seqs = data.get("sequences")
    if isinstance(seqs, list):
        trace.sequences = seqs

    return {"ok": True, "data": compact}, trace


# ── tool loop ───────────────────────────────────────────────────────────────
def _interpreter_call(client: OpenAI, messages: list[dict]) -> str:
    """Run the interpreter LLM call (evidence already fetched).

    thinking=OFF, temperature<=0.1, tool_choice=none — the interpreter only
    reads the compact evidence and writes the natural-language answer.
    """
    t = time.perf_counter()
    response = client.chat.completions.create(
        model=MODEL,
        messages=messages,
        tools=TOOLS,
        tool_choice="none",
        temperature=ANSWER_TEMPERATURE,
        max_tokens=ANSWER_MAX_TOKENS,
        extra_body=EXTRA_BODY or None,
    )
    log_time("interpreter", t)
    msg = response.choices[0].message
    text = (msg.content or "").strip()
    if not text:
        finish = response.choices[0].finish_reason
        print(
            f"[agent] WARNING: empty answer (finish_reason={finish}); "
            f"raise PANGC_ANSWER_MAX_TOKENS (currently {ANSWER_MAX_TOKENS})",
            file=sys.stderr, flush=True,
        )
    return text


def _interpreter_messages(question: str, result: dict) -> list[dict]:
    """Build the interpreter message list from a fetched evidence envelope."""
    return [
        {"role": "system", "content": INSTRUCTIONS},
        {"role": "user", "content": question},
        {
            "role": "assistant",
            "content": "",
            "tool_calls": [
                {
                    "id": "call_0",
                    "type": "function",
                    "function": {
                        "name": "query_pangc",
                        "arguments": json.dumps(
                            {"query_type": "prefetched", "value": "prefetched"},
                            ensure_ascii=False,
                        ),
                    },
                }
            ],
        },
        {
            "role": "tool",
            "tool_call_id": "call_0",
            "content": json.dumps(result, ensure_ascii=False),
        },
    ]


def ask_direct(
    question: str, route: RouteDecision, client: OpenAI
) -> tuple[str, list[Trace]]:
    """Fast path: a single structured ID was detected locally.

    detector -> query_pangc() -> compact_for_agent() -> interpreter.
    No router LLM round.
    """
    include_sequence = wants_sequence(question)
    include_isoforms = wants_isoforms(question)
    if DEBUG:
        print(f"[agent] direct intent: seq={include_sequence} "
              f"isoforms={include_isoforms}", file=sys.stderr, flush=True)

    t = time.perf_counter()
    result, trace = query_pangc(
        query_type=route.query_type or "",
        value=route.value or "",
        include_sequence=include_sequence,
        include_isoforms=include_isoforms,
    )
    log_time("query_pangc", t)

    messages = _interpreter_messages(question, result)
    text = _interpreter_call(client, messages)
    return text, [trace]


def ask_via_llm_router(
    question: str, client: OpenAI
) -> tuple[str, list[Trace]]:
    """Fallback path: no unique structured ID — let the LLM router decide.

    LLM router -> query_pangc() -> compact_for_agent() -> interpreter.
    """
    messages: list[dict] = [
        {"role": "system", "content": ROUTER_INSTRUCTIONS},
        {"role": "user", "content": question},
    ]
    traces: list[Trace] = []

    t = time.perf_counter()
    response = client.chat.completions.create(
        model=MODEL,
        messages=messages,
        tools=TOOLS,
        tool_choice="auto",
        temperature=0,
        max_tokens=ROUTER_MAX_TOKENS,
        extra_body=EXTRA_BODY or None,
    )
    log_time("LLM router", t)

    msg = response.choices[0].message
    tool_calls = getattr(msg, "tool_calls", None) or []
    if not tool_calls:
        # The router failed to emit a tool call — return its text (usually an
        # explanation) rather than crashing.
        return (msg.content or "").strip(), traces

    for tc in tool_calls:
        if tc.function.name != "query_pangc":
            continue
        try:
            args = json.loads(tc.function.arguments or "{}")
        except json.JSONDecodeError:
            continue
        if DEBUG:
            print("[agent] router tool_call query_pangc "
                  f"args={json.dumps(args, ensure_ascii=False)}",
                  file=sys.stderr, flush=True)
        t = time.perf_counter()
        result, trace = query_pangc(
            query_type=args.get("query_type", ""),
            value=args.get("value", ""),
            include_sequence=bool(args.get("include_sequence")),
            include_isoforms=bool(args.get("include_isoforms")),
        )
        log_time(f"query_pangc({args.get('value')})", t)
        traces.append(trace)

        messages = _interpreter_messages(question, result)
        text = _interpreter_call(client, messages)
        return text, traces

    return "", traces


def ask(question: str, client: OpenAI) -> tuple[str, list[Trace]]:
    """Route the question, then answer it.

    Deterministic work (ID detection, --seq/--isoforms intent) happens locally;
    only fuzzy routing and evidence interpretation go to the LLM.

    Returns ``(answer_text, traces)``.
    """
    total = time.perf_counter()

    t = time.perf_counter()
    route = route_question(question)
    log_time("detector", t)

    if DEBUG:
        print(f"[router] mode={route.mode}", file=sys.stderr, flush=True)
        print(f"[router] reason={route.reason}", file=sys.stderr, flush=True)
        if route.query_type:
            print(f"[router] query_type={route.query_type}",
                  file=sys.stderr, flush=True)
        if route.value:
            print(f"[router] value={route.value}", file=sys.stderr, flush=True)
        print(f"[agent] thinking={'ON' if THINKING else 'OFF'}",
              file=sys.stderr, flush=True)
        print(f"[agent] temperature={ANSWER_TEMPERATURE}",
              file=sys.stderr, flush=True)
        print(f"[agent] answer_max_tokens={ANSWER_MAX_TOKENS}",
              file=sys.stderr, flush=True)

    if route.mode == "unsupported":
        # Deterministic refusal: no LLM call, no query_pangc call.
        answer = unsupported_message(route.value or "")
        traces: list[Trace] = []
    elif route.mode == "direct":
        answer, traces = ask_direct(question, route, client)
    else:
        answer, traces = ask_via_llm_router(question, client)

    log_time("TOTAL", total)
    return answer, traces


# ── renderer ────────────────────────────────────────────────────────────────
def render(interpretation: str, traces: list[Trace]) -> str:
    """Append the exact tool trace(s) to the LLM interpretation.

    The command and raw stdout are emitted verbatim — never rewritten,
    truncated, or fabricated by the model.
    """
    parts = [interpretation.rstrip(), ""]

    if not traces:
        parts.append("── TOOL TRACE ──")
        parts.append("(no query.py call was made)")
        return "\n".join(parts)

    for i, tr in enumerate(traces, 1):
        header = "── TOOL TRACE ──" if len(traces) == 1 else \
                 f"── TOOL TRACE {i}/{len(traces)} ──"
        parts.append(header)
        parts.append("")
        parts.append("$ " + tr.command)
        parts.append("")
        parts.append(tr.stdout.rstrip("\n"))
        if tr.stderr.strip():
            parts.append("")
            parts.append("[stderr]")
            parts.append(tr.stderr.rstrip("\n"))
        parts.append("")

        # Full, untruncated sequences (the CLI trace shows them with "…").
        if tr.sequences:
            parts.append("── SEQUENCES (full) ──")
            parts.append("")
            for seq in tr.sequences:
                pid = seq.get("original_protein_id") or seq.get("protein_key")
                length = seq.get("length")
                parts.append(f"> {pid}  len={length}")
                parts.append(seq.get("sequence", ""))
                parts.append("")

    return "\n".join(parts).rstrip() + "\n"


# ── CLI ─────────────────────────────────────────────────────────────────────
def main() -> int:
    parser = argparse.ArgumentParser(
        description="panGC evidence-aware query agent (Chat Completions)"
    )
    parser.add_argument("question", nargs="+", help="Natural-language question")
    args = parser.parse_args()
    question = " ".join(args.question).strip()

    if not MODEL:
        print("ERROR: PANGC_LLM_MODEL is not set", file=sys.stderr)
        return 1
    if not QUERY.exists():
        print(f"ERROR: query.py not found: {QUERY}", file=sys.stderr)
        return 1

    client = OpenAI(api_key=API_KEY, base_url=BASE_URL, timeout=API_TIMEOUT)

    try:
        answer, traces = ask(question, client)
    except Exception as exc:  # noqa: BLE001 — surface any API error cleanly
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print(render(answer, traces))
    return 0


if __name__ == "__main__":
    sys.exit(main())
