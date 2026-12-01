#!/usr/bin/env python3
"""
Step 01 — Normalize / rename (all 3 founders).

Implements the panGC naming contract (design.md §2.2, FRAMEWORK §0.2):
  - seqid:  native -> {prefix}_Chr{n}   (via config `seqid_map`)
  - gene:   {prefix}_G{NNNNNN}          (genomic order)
  - mRNA:   {gene_key}.{isoform}
  - CDS/exon/UTR: {gene_key}.{isoform}.{CDS|exon|five|three}{n}
  - every feature keeps `orig_ID`; `source` column -> prefix

Emits, per founder, under work/01_norm/:
  {founder}.gff3                 normalized GFF3
  {founder}.fasta (+ .fai)       normalized genome
  {founder}.pep.fa               normalized protein (transcript IDs renamed)
  id_maps/{founder}_chr_map.tsv  native -> normalized seqid
  id_maps/{founder}_gene_map.tsv old_gene -> new_gene (+ mRNA)

Usage:
  python3 pipeline/scripts/01_normalize.py --config pipeline/config.yaml
  python3 pipeline/scripts/01_normalize.py --config pipeline/config.yaml --founder zh11
"""
from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import (  # noqa: E402
    ensure_dir, fmt_attrs, load_config, open_maybe_gz, parse_gff_attrs,
    resolve, setup_logging,
)

log = setup_logging()

SUB_TYPES = {
    "CDS": "CDS",
    "exon": "exon",
    "five_prime_UTR": "five",
    "three_prime_UTR": "three",
}

# Feature types that carry no genomic structure and must be dropped before the
# rename cascade. The 9311 SnpEff GFF emits `polypeptide` rows (92,671) that
# duplicate the CDS span at the protein level; keeping them would break the
# Liftoff `-g` completeness contract and confuse gffread.
DROP_TYPES = {"polypeptide"}


def make_seqid_map(founder: dict) -> tuple[dict, list]:
    """Return (native->normalized seqid dict, ordered native seqid list)."""
    prefix = founder["prefix"]
    native = list(founder.get("native_seqids", []))
    smap = founder.get("seqid_map", "identity")
    out: dict[str, str] = {}
    if smap == "identity":
        for s in native:
            out[s] = f"{prefix}_{s}"
    else:
        pat = re.compile(smap["pattern"])
        repl = smap["replace"]
        for s in native:
            m = pat.match(s)
            if m:
                out[s] = pat.sub(repl, s)
            else:
                out[s] = f"{prefix}_{s}"
    return out, native


def chr_rank(native_seqids: list) -> dict:
    return {s: i for i, s in enumerate(native_seqids)}


def rename_fasta(in_path: Path, out_path: Path, seqid_map: dict,
                 prefix: str = "") -> int:
    """Rename seqids in a FASTA; write .fai. Returns #seqids renamed.

    Any seqid NOT covered by ``seqid_map`` (e.g. the 33 unplaced 9311 contigs
    that the GFF never references) is still sanitized: the part after the last
    ``|`` is kept and prefixed with the founder prefix. This guarantees every
    emitted seqid (a) carries the founder prefix and (b) contains no ``|``,
    which would otherwise break minimap2/liftoff/samtools indexing.
    """
    n = 0
    with open_maybe_gz(in_path) as fin, open(out_path, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                head = line[1:].rstrip("\n")
                old = head.split()[0]
                rest = head[len(old):]
                new = seqid_map.get(old)
                if new is None and "|" in old:
                    # 9311 FASTA headers are `RICE_9311_REF_3_GENOME|Chr1`;
                    # the GFF uses the bare `Chr1`. Try the part after the
                    # last `|` (no-op for founders without a `|`).
                    tail = old.rsplit("|", 1)[-1]
                    if tail in seqid_map:
                        old, new = tail, seqid_map[tail]
                if new is None:
                    # Unmapped seqid: sanitize (drop any `|`) and prefix it so
                    # the whole FASTA obeys the `{prefix}_*` convention.
                    tail = old.rsplit("|", 1)[-1]
                    new = f"{prefix}_{tail}" if prefix else tail
                if new != old:
                    n += 1
                fout.write(f">{new}{rest}\n")
            else:
                fout.write(line)
    # build .fai
    with open(out_path) as f, open(str(out_path) + ".fai", "w") as ff:
        name = None
        offset = 0
        bases = 0
        first_len = 0
        pos = 0
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    ff.write(f"{name}\t{bases}\t{offset}\t{first_len}\t{first_len+1}\n")
                name = line[1:].split()[0]
                offset = pos + len(line)
                bases = 0
                first_len = 0
            else:
                l = len(line.rstrip("\n"))
                if first_len == 0:
                    first_len = l
                bases += l
            pos += len(line)
        if name is not None:
            ff.write(f"{name}\t{bases}\t{offset}\t{first_len}\t{first_len+1}\n")
    return n


def rename_pep(in_path: Path, out_path: Path, tx_rename: dict) -> int:
    """Rename protein FASTA headers (transcript IDs) via tx_rename.

    The first whitespace token is tried first; if it is not a known transcript
    ID (e.g. the nipT2T protein FASTA uses a protein accession as the first
    token), fall back to the `OriTrascriptID=` / `mRNA=` field in the header.
    """
    n = 0
    with open_maybe_gz(in_path) as fin, open(out_path, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                head = line[1:].rstrip("\n")
                old = head.split()[0]
                rest = head[len(old):]
                new = tx_rename.get(old)
                if new is None:
                    # fall back to an embedded transcript ID field; prefer the
                    # explicit OriTrascriptID over the bare mRNA= accession
                    for pat in (r"OriTrascriptID=(\S+)", r"OriTranscriptID=(\S+)",
                                r"\bmRNA=(\S+)"):
                        m = re.search(pat, head)
                        if m and m.group(1) in tx_rename:
                            new = tx_rename[m.group(1)]
                            break
                if new is None:
                    # last resort: any whitespace token that is a known
                    # transcript ID. The 9311 pep header is
                    # `RICE_9311_REF_3_PEPT|Os9311G…p1 Os9311G…t1` — the
                    # transcript ID is the SECOND token, not the first.
                    for tok in head.split()[1:]:
                        if tok in tx_rename:
                            new = tx_rename[tok]
                            break
                if new is None:
                    new = old
                if new != old:
                    n += 1
                fout.write(f">{new}{rest}\n")
            else:
                # ⚠️ gffread emits '.' for INTERNAL STOP CODONS (verified: the
                #    genome translation at those exact CDS coords yields '*' at
                #    every dot position). DIAMOND 2.2.8 hangs FOREVER while
                #    loading a query containing '.' (verified: 906 lines in
                #    zh11.pep.fa -> 18h hang; '.'->'X' -> 31s).
                #    Primary fix = gffread -V in step 00 (drops the broken
                #    transcripts upstream). This sanitize is a DEFENSIVE layer
                #    so any residual '.' (e.g. a founder whose pep is supplied
                #    directly, not via gffread) can never hang a consumer.
                fout.write(line.replace(".", "X"))
    return n


def rebuild_gene_feats(feats: list) -> list:
    """Rebuild `gene` feature rows from mRNA `Parent` attributes (R5).

    Groups mRNA records by their `Parent` gene id, takes the union span
    (min start .. max end) and the mRNA strand/seqid, and emits synthetic
    `gene` feature tuples in the SAME shape as the native path:
    `(parts, attrs)` where `parts` is a 9-column GFF list and `attrs` carries
    `ID` = the gene id. Returns the list of rebuilt features.
    """
    spans: dict[str, dict] = {}
    for parts, attrs in feats:
        if parts[2] != "mRNA":
            continue
        gid = attrs.get("Parent", "")
        if not gid:
            continue
        start, end = int(parts[3]), int(parts[4])
        rec = spans.get(gid)
        if rec is None:
            spans[gid] = {"seqid": parts[0], "start": start, "end": end,
                          "strand": parts[6]}
        else:
            rec["start"] = min(rec["start"], start)
            rec["end"] = max(rec["end"], end)
    out = []
    for gid, rec in spans.items():
        parts = [rec["seqid"], "panGC", "gene", str(rec["start"]),
                 str(rec["end"]), ".", rec["strand"], ".", f"ID={gid}"]
        out.append((parts, {"ID": gid}))
    return out


def resolve_external_ids(native_gene_id: str) -> tuple[str, str]:
    """Resolve (rapdb_id, msu_id) from a founder-native gene id (R6).

    - MSU7 `LOC_Os01g01010`  -> rapdb `Os01g01010`, msu `LOC_Os01g01010`
    - RAP-DB `Os01g01010`    -> rapdb `Os01g01010`, msu `LOC_Os01g01010`
    - anything else (AGIS/ZH11) -> ("", "")
    """
    gid = native_gene_id.strip()
    m = re.match(r"^LOC_(Os\d+g\d+)$", gid)
    if m:
        return m.group(1), gid
    m = re.match(r"^(Os\d+g\d+)$", gid)
    if m:
        return gid, f"LOC_{gid}"
    return "", ""


def normalize_gff(in_path: Path, out_path: Path, founder: dict,
                  seqid_map: dict, ranks: dict) -> dict:
    """Full cascade rename of a GFF3. Returns stats + id maps."""
    prefix = founder["prefix"]
    gene_fmt = "{prefix}_G{index:06d}"

    # ---- pass 1: read all features ----
    feats = []
    with open_maybe_gz(in_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            if parts[2] in DROP_TYPES:
                continue
            feats.append((parts, parse_gff_attrs(parts[8])))

    # ---- pass 2: gene IDs in genomic order ----
    gene_feats = []
    for idx, (parts, attrs) in enumerate(feats):
        if parts[2] == "gene":
            gid = attrs.get("ID", "")
            gene_feats.append((ranks.get(parts[0], 99), int(parts[3]), gid, idx))
    # ⭐ R5 (design §3.5): some source GFFs carry only mRNA + children (no `gene`
    #    rows). Without gene features the rename cascade produces zero genes and
    #    every mRNA is orphaned. Rebuild gene features from the mRNA `Parent`
    #    attribute (union span) so the rest of the cascade is unchanged.
    if not gene_feats:
        rebuilt = rebuild_gene_feats(feats)
        feats = rebuilt + feats
        for idx, (parts, attrs) in enumerate(rebuilt):
            gid = attrs.get("ID", "")
            gene_feats.append((ranks.get(parts[0], 99), int(parts[3]), gid, idx))
        log.warning("no gene features in %s; rebuilt %d from mRNA Parent",
                    in_path.name, len(gene_feats))
    gene_feats.sort(key=lambda x: (x[0], x[1]))

    gene_rename: dict[str, str] = {}
    for i, (_, _, old_id, _) in enumerate(gene_feats, 1):
        gene_rename[old_id] = gene_fmt.format(prefix=prefix, index=i)

    # ---- pass 3: mRNA rename ----
    mrna_rename: dict[str, str] = {}
    mrna_parent: dict[str, str] = {}
    for parts, attrs in feats:
        if parts[2] != "mRNA":
            continue
        old_mrna = attrs.get("ID", "")
        parent = attrs.get("Parent", "")
        mrna_parent[old_mrna] = parent
        if parent in gene_rename:
            # isoform = trailing digits of the mRNA ID (handles `.1`, `.mRNA1`)
            m = re.search(r"(\d+)$", old_mrna)
            iso = m.group(1) if m else "1"
            mrna_rename[old_mrna] = f"{gene_rename[parent]}.{iso}"

    # ---- pass 4: sub-feature counters (generated inline in pass 5) ----
    # ⚠️ Sub-feature IDs are generated per (parent mRNA, tag) DURING the write
    #    pass, NOT pre-computed in a dict keyed by the old ID. AFZ-style GFFs
    #    (zh11) omit `ID=` on exon/CDS/UTR entirely, so an old-ID-keyed dict
    #    collapses every ID-less row onto the single key "" — which previously
    #    gave all 901,105 zh11 UTR rows the same ID. Keying by parent instead
    #    makes the counter correct regardless of whether the source has IDs.
    counters: dict[str, dict] = defaultdict(lambda: defaultdict(int))

    # ---- pass 5: write ----
    gene_map_rows = []
    written = 0
    with open(out_path, "w") as fout:
        fout.write("##gff-version 3\n")
        fout.write(f"# panGC step 01 normalize: {prefix}\n")
        fout.write(f"# source: {in_path.name}\n")
        for parts, attrs in feats:
            seqid = seqid_map.get(parts[0], parts[0])
            ftype = parts[2]
            old_id = attrs.get("ID", "")
            old_parent = attrs.get("Parent", "")
            new_attrs: dict[str, str] = {}

            if ftype == "gene":
                new_id = gene_rename.get(old_id, old_id)
                new_attrs["ID"] = new_id
                for k in ("Name", "Note", "InterPro", "Description"):
                    if attrs.get(k):
                        new_attrs[k] = attrs[k]
                new_attrs["orig_ID"] = old_id
            elif ftype == "mRNA":
                new_id = mrna_rename.get(old_id, old_id)
                new_attrs["ID"] = new_id
                new_attrs["Parent"] = gene_rename.get(old_parent, old_parent)
                for k in ("Name", "Note", "InterPro"):
                    if attrs.get(k):
                        new_attrs[k] = attrs[k]
                new_attrs["orig_ID"] = old_id
                gene_map_rows.append(
                    (old_parent, new_attrs["Parent"], old_id, new_id))
            elif ftype in SUB_TYPES:
                new_parent = mrna_rename.get(old_parent, old_parent)
                tag = SUB_TYPES[ftype]
                # preserve the source numbering when present (nipMSU/nipT2T),
                # otherwise assign the next free number for this parent+tag
                m = re.search(r"(\d+)$", old_id)
                n = int(m.group(1)) if m else counters[old_parent][tag] + 1
                counters[old_parent][tag] = max(counters[old_parent][tag], n)
                new_attrs["ID"] = f"{new_parent}.{tag}{n}"
                new_attrs["Parent"] = new_parent
                if old_id:
                    new_attrs["orig_ID"] = old_id
            else:
                new_attrs = dict(attrs)
                if old_id:
                    new_attrs["orig_ID"] = old_id

            phase = parts[7] if len(parts) > 7 else "."
            fout.write(
                f"{seqid}\t{prefix}\t{ftype}\t{parts[3]}\t{parts[4]}\t"
                f"{parts[5]}\t{parts[6]}\t{phase}\t{fmt_attrs(new_attrs)}\n"
            )
            written += 1

    return {
        "n_genes": len(gene_feats),
        "n_features": written,
        "gene_rename": gene_rename,
        "mrna_rename": mrna_rename,
        "gene_map_rows": gene_map_rows,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 01 normalize")
    ap.add_argument("--config", default=None)
    ap.add_argument("--founder", default=None,
                    help="only normalize this founder key")
    args = ap.parse_args()

    cfg = load_config(args.config)
    outdir = ensure_dir(resolve(cfg, cfg["steps"]["normalize"]["outdir"]))
    idmap_dir = ensure_dir(outdir / "id_maps")

    # ⭐ R6: reset the cross-founder provenance files so a rerun does not append
    #    duplicates (they are written in append mode inside the founder loop).
    for fn in ("legacy_id_map.tsv", "provenance.tsv"):
        p = idmap_dir / fn
        if p.exists():
            p.unlink()

    founders = cfg["founders"]
    keys = [args.founder] if args.founder else list(founders.keys())

    for key in keys:
        f = founders[key]
        prefix = f["prefix"]
        log.info("=== normalize %s (prefix=%s) ===", key, prefix)
        seqid_map, native = make_seqid_map(f)
        ranks = chr_rank(native)

        # genome fasta
        fasta_out = outdir / f"{key}.fasta"
        n_seq = rename_fasta(resolve(cfg, f["fasta"]), fasta_out, seqid_map,
                             prefix=prefix)
        log.info("  fasta: %s (%d seqids renamed)", fasta_out.name, n_seq)

        # gff
        gff_out = outdir / f"{key}.gff3"
        stats = normalize_gff(resolve(cfg, f["gff"]), gff_out, f, seqid_map, ranks)
        log.info("  gff: %s (%d genes, %d features)",
                 gff_out.name, stats["n_genes"], stats["n_features"])

        # protein (renamed transcript IDs)
        pep_out = outdir / f"{key}.pep.fa"
        n_pep = rename_pep(resolve(cfg, f["pep"]), pep_out, stats["mrna_rename"])
        log.info("  pep: %s (%d transcript IDs renamed)", pep_out.name, n_pep)

        # id maps
        with open(idmap_dir / f"{key}_chr_map.tsv", "w") as fh:
            fh.write("native_seqid\tnormalized_seqid\n")
            for old, new in seqid_map.items():
                fh.write(f"{old}\t{new}\n")
        with open(idmap_dir / f"{key}_gene_map.tsv", "w") as fh:
            fh.write("old_gene_id\tnew_gene_id\told_mrna_id\tnew_mrna_id\n")
            for row in stats["gene_map_rows"]:
                fh.write("\t".join(row) + "\n")
        log.info("  id_maps: %s_chr_map.tsv, %s_gene_map.tsv (%d rows)",
                 key, key, len(stats["gene_map_rows"]))

        # ⭐ R6 (design §3.6): legacy_id_map.tsv + provenance.tsv.
        #    legacy_id_map: new_gene_id -> old_gene_id -> rapdb_id -> msu_id.
        #    provenance:    full source chain for each new_gene_id.
        src_gff = resolve(cfg, f["gff"])
        liftover_file = f.get("liftover_file", "")
        with open(idmap_dir / "legacy_id_map.tsv", "a") as fh:
            if fh.tell() == 0:
                fh.write("new_gene_id\told_gene_id\trapdb_id\tmsu_id\n")
            for old_gid, new_gid in stats["gene_rename"].items():
                rapdb, msu = resolve_external_ids(old_gid)
                fh.write(f"{new_gid}\t{old_gid}\t{rapdb}\t{msu}\n")
        with open(idmap_dir / "provenance.tsv", "a") as fh:
            if fh.tell() == 0:
                fh.write("new_gene_id\toriginal_file\toriginal_id\t"
                         "liftover_file\tintermediate_id\tfinal_id\n")
            for old_gid, new_gid in stats["gene_rename"].items():
                fh.write(f"{new_gid}\t{src_gff}\t{old_gid}\t"
                         f"{liftover_file}\t\t{new_gid}\n")
        log.info("  id_maps: legacy_id_map.tsv, provenance.tsv (%d genes)",
                 len(stats["gene_rename"]))

        # ---- validation ----
        gff_seqids = set()
        with open(gff_out) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                gff_seqids.add(line.split("\t", 1)[0])
        fasta_seqids = set()
        with open(fasta_out) as fh:
            for line in fh:
                if line.startswith(">"):
                    fasta_seqids.add(line[1:].split()[0])
        orphan = gff_seqids - fasta_seqids
        if orphan:
            log.error("  ORPHAN GFF seqids not in fasta: %s", orphan)
            return 1
        log.info("  OK: GFF seqids ⊂ fasta seqids (%d seqids)", len(gff_seqids))

    log.info("step 01 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
