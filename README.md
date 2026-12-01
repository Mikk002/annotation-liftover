# annotation-liftover

Scripts for the **panGC** annotation-liftover pipeline: transfer and reconcile gene
annotations across rice genomes, then build a queryable gene-correspondence database.

The pipeline takes a **Nipponbare T2T (nipT2T)** annotation as the anchor and asks, for
every anchor gene, *what happened to it* in the other genomes:

| Genome | Role | Namespace |
|---|---|---|
| `nipT2T` (Nipponbare T2T) | anchor / source of truth | AGIS |
| `nipMSU` (Nipponbare MSU7) | reference, official crosswalk to nipT2T | MSU |
| `zh11` (Zhonghua 11, japonica) | liftover target | ZH11 |
| `r9311` (93-11, indica) | liftover target | R9311 |

Evidence is combined from **Liftoff** (structural transfer), **miniprot** (protein→DNA),
**MCScanX** (synteny), **OrthoFinder** (orthogroups / orthologs / paralogs), **DIAMOND**
(protein similarity), **hmmscan/Pfam** (domains) and **Ks** dating, and is finally
collapsed into a per-gene conclusion exposed through a SQLite database and a query CLI.

---

## Layout

These scripts are designed to live at `<pipeline_root>/scripts/` and read
`<pipeline_root>/config.yaml`. All paths in the config are relative to the pipeline root,
so the whole tree is relocatable.

```
pipeline/
├── config.yaml          # founders, tool paths, thresholds, step switches
├── data/                # input FASTA / GFF / pep / CDS per founder
├── work/                # per-step outputs (NN_<step>/)
├── reports/             # rendered reports
└── scripts/             # ← this repository
```

## Pipeline steps

Steps are numbered and mostly idempotent. Heavy steps (liftoff, miniprot, diamond,
mcscanx, orthofinder) must run on a compute node — use `submit.sh` to send them to Slurm.

### 00 — Input preparation & QC

| Script | Purpose |
|---|---|
| `00_extract_zh11.sh` | Freeze the `gffread` call that extracts ZH11 CDS/protein. |
| `00_internal_stop_report.py` | Translate CDS ourselves and report in-frame stop codons (gffread silently emits `.`, which hangs DIAMOND). |
| `00b_busco_qc.sh` | BUSCO 5.8.3 completeness QC on genome assemblies + protein annotations. |
| `00b_busco_plot.py` | Stacked completeness barplots + `qc_summary.tsv` from BUSCO JSON. |
| `00c_busco_extra_plots.py` | Positional BUSCO views: karyoplot, chromoplot, synteny. |

### 01 — Normalize / rename

| Script | Purpose |
|---|---|
| `01_normalize.py` | Apply the panGC naming contract to all founders: `seqid → {prefix}_Chr{n}`, `gene → {prefix}_G{NNNNNN}` (genomic order), `transcript → {gene}.{isoform}`; keeps `orig_ID` for traceability. |

### 02–05 — Annotation transfer & classification

| Script | Purpose |
|---|---|
| `02_liftoff.sh` | Liftoff: transfer the full nipT2T gene model (gene+mRNA+CDS+exon+UTR) onto zh11 coordinates. |
| `03_miniprot.sh` | miniprot: align nipT2T proteins to zh11 DNA for CDS-level coverage / frameshift / premature-stop evidence. |
| `04_classify.py` | Preliminary coding assessment — cross-reference Liftoff + miniprot to assign each source gene a preliminary status in the target. |
| `05_enriched.py` | Merge native + liftoff models into an enriched GFF and resolve multi-model conflicts. |
| `05b_conflict_classify.py` | Explain *why* liftoff and native annotations disagree for overlapping genes (structural + sequence evidence). |
| `05b_pfam_scan.sh` | hmmscan/Pfam domain annotation sidecar (domain evidence for conflict class C). |
| `05b_validate.py` | Acceptance checks A1–A10 for the conflict-classification step. |
| `qc_liftoff_miniprot.py` | QC gate: intersect Liftoff-unmapped genes with miniprot protein evidence — genes Liftoff could not transfer may still be present at the protein level. |

### 06–08 — Synteny, orthology, gene-level classification

| Script | Purpose |
|---|---|
| `06_mcscanx.sh` | MCScanX pairwise collinearity across the three founders (validate NIP crosswalk, infer ZH11). |
| `07_orthofinder.sh` | OrthoFinder orthogroups (keeps gene trees + pairwise orthologues). |
| `07b_build_rep_proteomes.py` | Build one-representative-transcript proteomes per founder for OrthoFinder v3. |
| `07b_orthofinder_v3.sh` | Full OrthoFinder v3 run (gene trees, species tree, pairwise orthologs, duplication events). |
| `08_integrate.py` | Integrate all evidence into a gene correspondence matrix (official crosswalk = ground truth for NIP internal). |
| `08b_gene_level_classify.py` | Gene-level 1:1 / PAV / CNV + synteny + ortholog/paralog classification. |
| `08c_duplication_mode.sh` | MCScanX `duplicate_gene_classifier` on self-BLASTP hits → native duplication modes. |
| `08c_merge_dup_mode.py` | Merge MCScanX duplicate classes with OrthoFinder paralog pairs → adds the `transposed` class. |
| `08d_build_class_samples.py` | Sample paralog pairs per duplication class for cross-class Ks comparison. |
| `08d_kaks.sh` | Ks dating via MCScanX `add_ka_and_ks_to_collinearity.pl` + BioPerl. |
| `08d_ks_summary.py` | Summarise Ks per duplication class. |

### 09–13 — Divergence, database, validation

| Script | Purpose |
|---|---|
| `09_divergence.py` | Protein identity + domain-architecture change per orthologue pair (terminal node of the decision tree). |
| `10_build_db.py` | Build the query artifact: SQLite with a PostgreSQL-ready normalized schema. |
| `11_validate.py` | Validate the query artifact against the checks declared in `config.yaml`. |
| `qc_likefix_before_after.py` | QC: genome-wide before/after diff of `evidence_summary` snapshots for the Layer-2 `LIKE`/`ESCAPE` fix (status-distribution shifts per founder). |
| `12_blastn_rescue.py` | blastn rescue for genes dropped by `gffread -V` (in-frame stop codons). |
| `13_isoform_divergence.py` | Isoform-level divergence sidecar for associated candidates. |

### 14–19 — Founder overview, Liftoff QC, duplication architecture

| Script | Purpose |
|---|---|
| `14_founder_overview.py` | Founder-mapping overview: how completely and unambiguously anchor genes are recovered in ZH11 vs 93-11. |
| `15_validate_founder_overview.py` | Independent validator for the founder overview (re-derives degrees / reciprocal uniqueness). |
| `16_liftoff_alignment_qc.py` | Per-gene Liftoff alignment QC from the saved minimap2 SAM + raw GFF3 → `liftoff_mapping_class` taxonomy. |
| `17_liftoff_qc_visualization.py` | Plot-ready TSVs + Plotly figure specs + HTML report fragment for Liftoff QC. |
| `18_validate_liftoff_qc_viz.py` | Independent validator for the Liftoff QC visualization. |
| `19_gene_master.py` | Build the consolidated gene master table. |
| `19b_dup_stats.py` | Duplication-architecture statistics from the gene master table. |
| `19c_ks_full_fit.py` | Full Ks recompute + Gaussian-mixture fitting for WGD dating. |

### Query & deployment

| Script | Purpose |
|---|---|
| `query.py` | Query CLI over the panGC SQLite database (gene lookup, orthologs, evidence). |
| `query_agent.py` | Natural-language query agent over the same database (LLM router + interpreter). |
| `deploy_query.sh` | Refresh the read-only shared query deployment (DB + scripts + config + tutorial). |
| `submit.sh` | Submit a heavy step to the Slurm `debug` partition. |
| `_common.py` | Shared helpers: config loading, GFF/FASTA parsing, representative-transcript selection, naming. |

---

## Usage

```bash
# 1. Edit config.yaml (founders, tool paths, thresholds)
# 2. Run a light step directly
python3 scripts/01_normalize.py --config config.yaml

# 3. Run a heavy step on a compute node
bash scripts/submit.sh 02_liftoff.sh
bash scripts/submit.sh --all-heavy

# 4. Query the resulting database
python3 scripts/query.py --db work/10_query/pangc.sqlite --name OsSPL14
```

Most scripts accept `--config <path>` and write into `work/NN_<step>/`. See each script's
module docstring for exact arguments and outputs.

## Requirements

- Python 3.10+ (`_common.py` uses modern typing)
- Liftoff 1.6.3, miniprot 0.13, gffread 0.12.9, minimap2, samtools, bedtools, seqkit, mafft
- DIAMOND 2.2.8, MCScanX, OrthoFinder 3.x
- BUSCO 5.8.3 + `buscoplotpy` (QC steps only)
- hmmscan/HMMER + Pfam-A (domain evidence only)
- Slurm (for `submit.sh`; set `compute.scheduler: "none"` to run locally)

Tool paths are declared explicitly in `config.yaml` — this cluster has no system PATH for
most of them.

## Notes

- Coordinates are **1-based, closed** throughout.
- The official NIP MSU7 ↔ NIP-T2T crosswalk is treated as **ground truth**; MCScanX,
  protein similarity and genome alignment are used only to *validate* it and to *infer*
  mappings involving ZH11 (which has no official crosswalk).
- `orig_ID` is preserved on every renamed feature so results can always be traced back to
  the native annotation.
