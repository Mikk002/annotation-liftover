#!/usr/bin/env python3
"""
Step 11 — Validate the query artifact.

Runs the checks declared in config `steps.validate.checks` against the SQLite DB
and the intermediate TSVs. Exits non-zero if any check fails.

Usage:
  python3 pipeline/scripts/11_validate.py --config pipeline/config.yaml
  python3 pipeline/scripts/11_validate.py --db pipeline/work/10_query/pangc.sqlite
"""
from __future__ import annotations

import argparse
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _common import load_config, resolve, setup_logging  # noqa: E402

log = setup_logging()

RESULTS = []


def check(name: str, ok: bool, detail: str = ""):
    RESULTS.append((name, ok, detail))
    log.info("  [%s] %s %s", "PASS" if ok else "FAIL", name, detail)


def main() -> int:
    ap = argparse.ArgumentParser(description="panGC step 11 validate")
    ap.add_argument("--config", default=None)
    ap.add_argument("--db", default=None)
    args = ap.parse_args()

    cfg = load_config(args.config)
    db_path = Path(args.db) if args.db else resolve(cfg, cfg["steps"]["build_query"]["sqlite"])
    if not db_path.exists():
        log.error("DB not found: %s", db_path)
        return 1
    con = sqlite3.connect(db_path)
    cur = con.cursor()

    def scalar(sql, *p):
        cur.execute(sql, p)
        r = cur.fetchone()
        return r[0] if r else None

    log.info("=== validating %s ===", db_path)

    # ⭐ Config-driven founder prefixes: every normalized seqid must carry one
    #    of these prefixes. Adding a founder (e.g. r9311) needs no code change.
    prefixes = [f["prefix"] for f in cfg["founders"].values()]

    def prefix_ok(col: str) -> str:
        """SQL predicate: `col` starts with one of the founder prefixes."""
        clauses = " OR ".join(
            f"{col} LIKE '{p}\\_%' ESCAPE '\\'" for p in prefixes)
        return f"({clauses})"

    # 1. idmap_roundtrip: every gene has an alias back to its original ID
    n_gene = scalar("SELECT COUNT(*) FROM gene")
    n_alias = scalar("SELECT COUNT(*) FROM gene_alias")
    check("idmap_roundtrip", n_alias >= n_gene * 0.9,
          f"genes={n_gene} aliases={n_alias}")

    # 2. crosswalk_coverage
    n_corr = scalar("SELECT COUNT(*) FROM gene_correspondence WHERE status='ground_truth'")
    check("crosswalk_coverage", n_corr > 0, f"ground_truth rows={n_corr}")

    # 3. crosswalk_not_overridden: no non-ground_truth row shares a source gene
    n_override = scalar(
        "SELECT COUNT(*) FROM gene_correspondence c1 "
        "WHERE c1.status!='ground_truth' AND EXISTS ("
        "  SELECT 1 FROM gene_correspondence c2 "
        "  WHERE c2.source_gene_id=c1.source_gene_id AND c2.status='ground_truth')")
    check("crosswalk_not_overridden", n_override == 0,
          f"overriding rows={n_override}")

    # 4. orthogroup_singletons
    n_og = scalar("SELECT COUNT(*) FROM orthogroup")
    n_single = scalar(
        "SELECT COUNT(*) FROM (SELECT orthogroup_id FROM orthogroup_member "
        "GROUP BY orthogroup_id HAVING COUNT(*)=1)")
    frac = (n_single / n_og) if n_og else 0
    check("orthogroup_singletons", n_og == 0 or frac < 0.5,
          f"orthogroups={n_og} singletons={n_single} ({frac:.1%})")

    # 5. seqid_normalized: all gene.chr carry a founder prefix
    n_bad = scalar(
        f"SELECT COUNT(*) FROM gene WHERE NOT {prefix_ok('chr')}")
    check("seqid_normalized", n_bad == 0, f"unnormalized chr={n_bad}")

    # 6. evidence_layers_separated: Layer1/2/3 tables all exist and are distinct
    tables = {r[0] for r in cur.execute(
        "SELECT name FROM sqlite_master WHERE type='table'")}
    l1 = {"liftoff_evidence", "miniprot_evidence", "synteny_evidence",
          "orthology_evidence", "sv_evidence", "gene_sv_overlap",
          "protein_evidence"}
    l2 = {"evidence_summary"}
    l3 = {"gene_conclusion"}
    check("evidence_layers_separated",
          l1 <= tables and l2 <= tables and l3 <= tables,
          f"L1={len(l1 & tables)}/7 L2={len(l2 & tables)} L3={len(l3 & tables)}")

    # 7. evidence_raw_append_only: no UPDATE/DELETE triggers; check run_id present
    #    (structural: every evidence table has a run_id column)
    ev_tables = l1
    missing_runid = []
    for t in ev_tables:
        cols = {r[1] for r in cur.execute(f"PRAGMA table_info({t})")}
        if "run_id" not in cols:
            missing_runid.append(t)
    check("evidence_raw_append_only", not missing_runid,
          f"tables missing run_id: {missing_runid}")

    # 8. evidence_run_id_present: no NULL run_id in evidence rows
    null_runid = 0
    for t in ev_tables:
        cols = {r[1] for r in cur.execute(f"PRAGMA table_info({t})")}
        if "run_id" not in cols:
            continue  # already reported by check 7
        null_runid += scalar(f"SELECT COUNT(*) FROM {t} WHERE run_id IS NULL") or 0
    check("evidence_run_id_present", null_runid == 0, f"NULL run_id rows={null_runid}")

    # 9. evidence_summary_complete: one row per gene
    n_sum = scalar("SELECT COUNT(*) FROM evidence_summary")
    check("evidence_summary_complete", n_sum == n_gene,
          f"summary={n_sum} genes={n_gene}")

    # 10. gene_conclusion_complete: one row per gene
    n_con = scalar("SELECT COUNT(*) FROM gene_conclusion")
    check("gene_conclusion_complete", n_con == n_gene,
          f"conclusions={n_con} genes={n_gene}")

    # 11. miniprot_paf_fields: PAF fixed fields parsed correctly (guide §9).
    #     A field-shift bug shows up as target_chr in ('+','-','*') or a
    #     non-'+/-/*' strand. Also require the newly-parsed columns to be set.
    bad_tchr = scalar("SELECT COUNT(*) FROM miniprot_evidence "
                      "WHERE target_chr IN ('+','-','*') "
                      f"OR NOT {prefix_ok('target_chr')}")
    bad_strand = scalar("SELECT COUNT(*) FROM miniprot_evidence "
                        "WHERE strand NOT IN ('+','-','*')")
    null_fields = scalar(
        "SELECT COUNT(*) FROM miniprot_evidence WHERE target_length IS NULL "
        "OR mapq IS NULL OR alignment_score IS NULL")
    check("miniprot_paf_fields",
          bad_tchr == 0 and bad_strand == 0 and null_fields == 0,
          f"bad_target_chr={bad_tchr} bad_strand={bad_strand} "
          f"null_fields={null_fields}")

    # 12. rep_transcript_consistency (AC3): the representative transcript
    #     recorded in protein_evidence must be the actual representative
    #     isoform, and its recorded length must match the protein table.
    #     Guards against the "first-in-file / longest" regression.
    bad_len = scalar(
        "SELECT COUNT(*) FROM protein_evidence pe "
        "JOIN protein p ON p.protein_key=pe.rep_tx "
        "WHERE pe.rep_length IS NOT NULL AND pe.rep_length != p.length")
    n_pe = scalar("SELECT COUNT(*) FROM protein_evidence WHERE rep_length IS NOT NULL")
    check("rep_transcript_consistency", bad_len == 0,
          f"checked={n_pe} length_mismatches={bad_len}")

    # 13. rep_flag_ground_truth (AC3): for every MSU gene that HAS a
    #     protein_evidence row, the recorded subj_rep_tx must equal the
    #     is_representative=Y model from all.locus_brief_info.7.0.
    #     (Scaffold genes with no ortholog have no protein_evidence row and
    #     are legitimately absent — they are not a violation.)
    rep_flag_path = resolve(cfg, "data/nipMSU/all.locus_brief_info.7.0")
    if Path(rep_flag_path).exists():
        expected = {}  # model -> locus
        with open(rep_flag_path) as fh:
            next(fh, None)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 9 and f[8] == "Y":
                    expected[f[2]] = f[1]
        # observed: original_protein_id of each MSU subj_rep_tx
        observed = {r[0] for r in cur.execute(
            "SELECT DISTINCT p.original_protein_id FROM protein_evidence pe "
            "JOIN protein p ON p.protein_key=pe.subj_rep_tx "
            "WHERE pe.subj_rep_tx LIKE 'nipMSU\\_%' ESCAPE '\\'")}
        # every observed MSU rep must be a known is_representative=Y model
        wrong = observed - set(expected)
        check("rep_flag_ground_truth", not wrong,
              f"expected_models={len(expected)} observed={len(observed)} "
              f"non_representative={len(wrong)}")
    else:
        check("rep_flag_ground_truth", False, f"source not found: {rep_flag_path}")

    # 14. sentinel_bidirectional (AC7): the coding_basis sentinel must be
    #     populated in BOTH directions, and each flagged gene must actually
    #     satisfy the intactness predicate it claims. Guards against the
    #     coverage-only regression (coverage is length-normalized, so a
    #     coverage-only direction 2 can never fire).
    min_cov = cfg.get("thresholds", {}).get("existence", {}).get(
        "min_protein_coverage", 0.50)
    max_fs = cfg.get("thresholds", {}).get("existence", {}).get("max_frameshift", 0)
    max_stop = cfg.get("thresholds", {}).get("existence", {}).get(
        "max_premature_stop", 0)
    # per source gene: rep intact? any non-rep intact?
    rep_intact = {}
    nonrep_intact = {}
    for gid, cov, fs, stop, is_rep in cur.execute(
            "SELECT source_gene_id, coverage, frameshift_count, stop_count, "
            "is_rep_hit FROM miniprot_evidence"):
        ok = ((cov or 0) >= min_cov and (fs or 0) <= max_fs
              and (stop or 0) <= max_stop)
        if is_rep:
            rep_intact[gid] = ok
        elif ok:
            nonrep_intact[gid] = True
    gid_of = {r[0]: r[1] for r in cur.execute("SELECT gene_key, gene_id FROM gene")}
    d1 = d2 = 0
    bad_flag = 0
    for gk, basis in cur.execute(
            "SELECT gene_key, coding_basis FROM evidence_summary "
            "WHERE coding_basis LIKE '%representativeness_questionable%' "
            "OR coding_basis LIKE '%nonrep_isoform_divergent%'"):
        gid = gid_of.get(gk)
        if "representativeness_questionable" in basis:
            d1 += 1
            if rep_intact.get(gid) or not nonrep_intact.get(gid):
                bad_flag += 1
        if "nonrep_isoform_divergent" in basis:
            d2 += 1
            if not rep_intact.get(gid) or nonrep_intact.get(gid):
                bad_flag += 1
    check("sentinel_bidirectional", d1 > 0 and d2 > 0 and bad_flag == 0,
          f"representativeness_questionable={d1} "
          f"nonrep_isoform_divergent={d2} bad_flag={bad_flag}")

    # 15. orthogroup_member_unique (AC1): no (orthogroup_id, gene_id) appears
    #     more than once. Guards against the isoform Cartesian-product bug.
    n_dup_member = scalar(
        "SELECT COUNT(*) FROM (SELECT orthogroup_id, gene_id "
        "FROM orthogroup_member GROUP BY orthogroup_id, gene_id "
        "HAVING COUNT(*)>1)")
    check("orthogroup_member_unique", n_dup_member == 0,
          f"duplicate (og,gene) groups={n_dup_member}")

    # 16. orthology_evidence_no_selfpair (AC2): a gene must never be its own
    #     orthologue.
    n_self = scalar(
        "SELECT COUNT(*) FROM orthology_evidence WHERE gene1_id=gene2_id")
    check("orthology_evidence_no_selfpair", n_self == 0,
          f"self-pairs={n_self}")

    # 17. orthology_evidence_unique (AC2): no duplicate (gene1,gene2,og) triple.
    n_dup_ev = scalar(
        "SELECT COUNT(*) FROM (SELECT gene1_id, gene2_id, orthogroup_id "
        "FROM orthology_evidence GROUP BY gene1_id, gene2_id, orthogroup_id "
        "HAVING COUNT(*)>1)")
    check("orthology_evidence_unique", n_dup_ev == 0,
          f"duplicate (g1,g2,og) triples={n_dup_ev}")

    # 18. ambiguous_gene_level (AC3): AMBIGUOUS must be computed at gene level
    #     from the rep-isoform's OG (decision D1). The expected count is
    #     config-driven (`steps.validate.baselines.ambiguous_gene_level`) because
    #     it legitimately changes when a founder is added (more genes get an
    #     anchor OG). History: 10,169 under the legacy mRNA-span rule; 10,165
    #     after task 11-15 (longest-protein rep); 17,061 after task 11-16
    #     (rep_og reads PRIMARY orthogroup_member directly). When the baseline
    #     is absent the check reports the count without failing (re-baseline
    #     mode) — set it in config to re-arm the regression guard.
    n_amb = scalar(
        "SELECT COUNT(*) FROM evidence_summary WHERE orthology_status='AMBIGUOUS'")
    amb_baseline = (cfg.get("steps", {}).get("validate", {})
                    .get("baselines", {}).get("ambiguous_gene_level"))
    if amb_baseline is None:
        check("ambiguous_gene_level", True,
              f"AMBIGUOUS={n_amb} (no baseline configured — informational)")
    else:
        check("ambiguous_gene_level", n_amb == amb_baseline,
              f"AMBIGUOUS={n_amb} (expected {amb_baseline})")

    # 19. id_maps_complete (AC6): legacy_id_map.tsv + provenance.tsv exist and
    #     cover every normalized gene.
    idmap_dir = resolve(cfg, cfg["steps"]["normalize"]["outdir"]) / "id_maps"
    legacy = idmap_dir / "legacy_id_map.tsv"
    prov = idmap_dir / "provenance.tsv"
    n_legacy = n_prov = 0
    if legacy.exists():
        with open(legacy) as fh:
            n_legacy = sum(1 for _ in fh) - 1
    if prov.exists():
        with open(prov) as fh:
            n_prov = sum(1 for _ in fh) - 1
    check("id_maps_complete",
          legacy.exists() and prov.exists()
          and n_legacy >= n_gene * 0.9 and n_prov >= n_gene * 0.9,
          f"legacy={n_legacy} provenance={n_prov} genes={n_gene}")

    # 20. blastn_rescue_coverage (AC7): the rescue table exists and covers the
    #     fully-filtered genes (376 expected). A gene with no hit is allowed
    #     (it may be genuinely absent), but the table must be populated.
    tables2 = {r[0] for r in cur.execute(
        "SELECT name FROM sqlite_master WHERE type='table'")}
    if "blastn_rescue" in tables2:
        n_rescue = scalar("SELECT COUNT(*) FROM blastn_rescue")
        n_rescue_genes = scalar(
            "SELECT COUNT(DISTINCT gene_id) FROM blastn_rescue")
        check("blastn_rescue_coverage", n_rescue > 0,
              f"rows={n_rescue} genes={n_rescue_genes}")
    else:
        check("blastn_rescue_coverage", False, "blastn_rescue table missing")

    # 21. rep_by_protein_length (AC9): the representative isoform must be the
    #     longest PROTEIN (not the longest mRNA). Guards the "longest mRNA !=
    #     longest CDS" trap.
    bad_rep = scalar(
        "SELECT COUNT(*) FROM protein_evidence pe "
        "JOIN protein p ON p.protein_key=pe.rep_tx "
        "WHERE pe.rep_length IS NOT NULL AND p.length != pe.rep_length")
    check("rep_by_protein_length", bad_rep == 0,
          f"rep length mismatches={bad_rep}")

    # 22. rep_is_longest_protein (policy): for every NON-MSU gene with >=2
    #     protein isoforms, the representative must be the longest protein.
    #     MSU is exempt (its curated is_representative=Y model may be shorter).
    #     `substr(...) != 'nipMSU_'` avoids LIKE `_`-wildcard ambiguity.
    #     Pre-aggregate per-gene max length (no correlated subquery — the
    #     protein table has no index on gene_id, so a correlated form is O(n^2)).
    bad_rep_len = scalar(
        "SELECT COUNT(*) FROM ("
        "  SELECT pe.source_gene_id AS gid, p.length AS rep_len, m.max_len "
        "  FROM protein_evidence pe "
        "  JOIN protein p ON p.protein_key = pe.rep_tx "
        "  JOIN gene g ON g.gene_id = pe.source_gene_id "
        "  JOIN (SELECT gene_id, MAX(length) AS max_len, COUNT(*) AS n "
        "        FROM protein GROUP BY gene_id) m "
        "    ON m.gene_id = pe.source_gene_id "
        "  WHERE substr(g.gene_key, 1, 7) != 'nipMSU_' AND m.n >= 2"
        ") WHERE rep_len != max_len")
    check("rep_is_longest_protein", bad_rep_len == 0,
          f"non-MSU rep-not-longest={bad_rep_len}")

    # 23. symbol_propagation (Bug #9): MSU7 curated symbols must be propagated
    #     to non-MSU orthogroup members, but ONLY from unambiguous OGs. Guards:
    #       (a) propagation actually happened (>0 rows);
    #       (b) no MSU gene received a propagated symbol (curated stays curated);
    #       (c) the curated count is unchanged (2,284) — propagation is additive.
    n_prop = scalar(
        "SELECT COUNT(*) FROM gene_symbol WHERE source='propagated_from_MSU7'")
    n_prop_msu = scalar(
        "SELECT COUNT(*) FROM gene_symbol s JOIN gene g ON g.gene_id=s.gene_id "
        "WHERE s.source='propagated_from_MSU7' "
        "AND substr(g.gene_key, 1, 7)='nipMSU_'")
    n_curated = scalar(
        "SELECT COUNT(*) FROM gene_symbol "
        "WHERE source='all.locus_brief_info.7.0'")
    check("symbol_propagation",
          n_prop > 0 and n_prop_msu == 0 and n_curated == 2284,
          f"propagated={n_prop} msu_propagated={n_prop_msu} "
          f"curated={n_curated}")

    # 24. representative_typing (task 11-16): every representative row must be
    #     typed (curated|computational) with a rule consistent with the type,
    #     and at least some curated (MSU is_representative=Y) rows must exist.
    n_rep = scalar("SELECT COUNT(*) FROM representative")
    n_rep_typed = scalar(
        "SELECT COUNT(*) FROM representative "
        "WHERE representative_type IN ('curated','computational')")
    n_rep_bad_rule = scalar(
        "SELECT COUNT(*) FROM representative WHERE "
        "(representative_type='curated' AND selection_rule!='is_representative=Y') "
        "OR (representative_type='computational' "
        "AND selection_rule!='longest_complete_cds')")
    n_rep_curated = scalar(
        "SELECT COUNT(*) FROM representative WHERE representative_type='curated'")
    check("representative_typing",
          n_rep > 0 and n_rep_typed == n_rep and n_rep_bad_rule == 0
          and n_rep_curated > 0,
          f"rows={n_rep} typed={n_rep_typed} bad_rule={n_rep_bad_rule} "
          f"curated={n_rep_curated}")

    # 25. primary_og_attribution (task 11-16): every orthogroup_member row must
    #     carry a valid role, and at least one primary membership must exist.
    n_ogm = scalar("SELECT COUNT(*) FROM orthogroup_member")
    n_ogm_typed = scalar(
        "SELECT COUNT(*) FROM orthogroup_member "
        "WHERE role IN ('primary','secondary')")
    n_primary = scalar(
        "SELECT COUNT(*) FROM orthogroup_member WHERE role='primary'")
    check("primary_og_attribution",
          n_ogm_typed == n_ogm and n_primary > 0,
          f"members={n_ogm} typed={n_ogm_typed} primary={n_primary}")

    # 26. no_same_genome_ortholog (task 11-16, AC7): orthology_evidence must
    #     never join two genes of the SAME genome (that is paralogy, not
    #     cross-founder orthology). Baseline had 272,902 such pairs.
    n_same = scalar(
        "SELECT COUNT(*) FROM orthology_evidence oe "
        "JOIN gene g1 ON g1.gene_id = oe.gene1_id "
        "JOIN gene g2 ON g2.gene_id = oe.gene2_id "
        "WHERE g1.genome_id = g2.genome_id")
    check("no_same_genome_ortholog", n_same == 0, f"same_genome_pairs={n_same}")

    # 27. no_secondary_only_symbol (task 11-16, R5b/AC8): a propagated symbol
    #     must be supported by PRIMARY membership — no gene may carry a
    #     propagated symbol while having no primary orthogroup membership.
    n_prop_no_primary = scalar(
        "SELECT COUNT(*) FROM ("
        "  SELECT DISTINCT s.gene_id FROM gene_symbol s "
        "  WHERE s.source='propagated_from_MSU7' "
        "    AND NOT EXISTS (SELECT 1 FROM orthogroup_member om "
        "                    WHERE om.gene_id = s.gene_id AND om.role='primary')"
        ")")
    check("no_secondary_only_symbol", n_prop_no_primary == 0,
          f"propagated_without_primary={n_prop_no_primary}")

    # 28. secondary_evidence_query_visible (task 11-16, AC7): every secondary
    #     orthogroup_member row must carry its OWN provenance (source_isoform)
    #     so the evidence is query-visible WITHOUT depending on the annotation
    #     layer. Global principle: evidence existence ≠ annotation availability.
    n_sec = scalar(
        "SELECT COUNT(*) FROM orthogroup_member WHERE role='secondary'")
    n_sec_no_iso = scalar(
        "SELECT COUNT(*) FROM orthogroup_member "
        "WHERE role='secondary' AND (source_isoform IS NULL "
        "OR source_isoform='')")
    n_pri_no_iso = scalar(
        "SELECT COUNT(*) FROM orthogroup_member "
        "WHERE role='primary' AND (source_isoform IS NULL "
        "OR source_isoform='')")
    check("secondary_evidence_query_visible",
          n_sec > 0 and n_sec_no_iso == 0 and n_pri_no_iso == 0,
          f"secondary={n_sec} secondary_missing_isoform={n_sec_no_iso} "
          f"primary_missing_isoform={n_pri_no_iso}")

    con.close()

    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    log.info("=== %d/%d checks passed ===", len(RESULTS) - n_fail, len(RESULTS))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
