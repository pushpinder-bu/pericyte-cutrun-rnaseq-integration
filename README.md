# pericyte-cutrun-rnaseq-integration

Analysis code for integrating promoter histone marks (CUT&RUN: H3K4me3, H3K27me3, IgG) with RNA-seq in
iPSC-derived Mesoderm, mesoderm-derived pericytes (mesPericyte, mesPC) and neural-crest-derived pericytes
(ncPericyte, ncPC). CReM, Boston University.

> **Data:** this repository holds code only. The data are unpublished and will be deposited (e.g. GEO) at
> publication; paths in the run scripts point to the BU SCC project folder.

## How the pieces fit

```
CUT&RUN FASTQs ──► cutrun-histone v1.1.1 (Nextflow) ──► BAMs, bigWigs, MACS2/SEACR peaks, promoter overlaps
                     github.com/pushpinder-bu/cutrun-histone        │
                     (pipeline_run/ = the exact run for this study) │
                                                                    ▼
                   scripts/00b: CUT&RUN promoter calls + read counts on MANE promoters
                                                                    │
RNA-seq counts (provider, featureCounts) ──► 01 QC ──► 02 promoter state vs expression
                                                 └──► 03 differential expression (edgeR) + enrichment
                                                          └──► 04 chromatin x expression integration
                                                          └──► 05 fate of Mesoderm bivalent promoters
                                                                    └──► 06 results folder (Excel + figures)
                                          07 locus figures (now also built into cutrun-histone: --locus_regions)
```

## Steps

| Step | Script | What it does | Output folder |
|---|---|---|---|
| pipeline | `pipeline_run/run_validation.qsub` | builds the samplesheet, runs cutrun-histone v1.1.1 on the 12 CUT&RUN samples, compares with the stand-alone analysis (`compare_validation.py`) | `results/` |
| 00b | `scripts/00b_mane_promoters_cutrun.qsub` | promoters at each gene's MANE Select TSS (± 2.5 kb); H3K4me3/H3K27me3 calls per cell type; promoter read counts (featureCounts `-O`) | `Overlap/*_mane*`, `Signal/counts_promoters_mane_O.txt` |
| 01 | `scripts/01_qc.R` | RNA-seq QC: library metrics, TMM, PCA, correlation, replicate concordance (flags, never removes), outlier/heterogeneity views | `QC/` |
| 02 | `scripts/02_promoter_state_vs_expression.R` | expression by promoter state (H3K4me3 only / bivalent / H3K27me3 only / unmarked) and by promoter signal | `Promoter_state_vs_expression_MANE/` |
| 03 | `scripts/03_de_edger.R` | edgeR QL DE (ncPC vs mesPC, Mesoderm vs mesPC), leave-one-replicate-out support, GSEA + ORA | `DE/` |
| 04 | `scripts/04_integration.R` | promoter signal comparison (MAnorm-like) on MANE promoters; each DEG classed as chromatin-supported / bivalent / opposite / mixed / no promoter change; enrichment per class | `Integration/` |
| 05 | `scripts/05_bivalent_resolution.R` | fate of Mesoderm-bivalent promoters in mesPC and ncPC, with expression change and enrichment | `Bivalent_resolution/` |
| 06 | `scripts/06_make_share_folder.py` | collects 01-05 into Excel workbooks (README sheet each) and numbered figures | `Results_for_Sandeep_<date>/` |
| 08 | `scripts/08_promoter_state_gene_lists.R` + `08b_build_differential_workbook.py` | CUT&RUN gene lists by promoter state, every gene in one list (bivalent genes on their own sheets), enrichment; builds `Differential_peaks_pericytes_v2.xlsx` | `Differential/` |
| 09a | `scripts/09a_motifs_homer.qsub` | HOMER known + de novo motifs: all H3K4me3 / H3K27me3 regions per cell type vs genome, and cell-type-specific vs shared regions (ncPC vs mesPC, Mesoderm vs mesPC, both directions) | `Motifs/` |
| 09b | `scripts/09b_tf_activity.R` | TF activity from target-gene expression (decoupleR ulm, DoRothEA A-C) for both comparisons and per sample; TF expression, DE and promoter state | `TF_activity/` |
| 10 | `scripts/10_tf_integration.py` | maps motifs to TF genes and combines motif enrichment with TF expression, DE, activity and promoter chromatin; candidate TF tiers; workbook + figures | `TF_motifs/` |
| 07 | `scripts/07_locus_plots.py` + `scripts/locus_regions.txt` | browser-style locus figures (CUT&RUN tracks + RNA) | `Locus_plots/` |

`02b_compare_promoter_definitions.R` compares promoter states between gene-start and MANE promoters.
`00_recount_promoters_cutrun.qsub` is the earlier gene-start version of 00b, kept for the record.

## Running on the BU SCC

```bash
git clone git@github.com:pushpinder-bu/pericyte-cutrun-rnaseq-integration.git ~/pericyte-cutrun-rnaseq-integration
mamba env create -f ~/pericyte-cutrun-rnaseq-integration/environment.yml     # once (or use the SCC R module)
cd /restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep
qsub ~/pericyte-cutrun-rnaseq-integration/scripts/00b_mane_promoters_cutrun.qsub
qsub ~/pericyte-cutrun-rnaseq-integration/scc/run_01.sh       # then run_02 ... run_05_06, run_07 in order
```
Each `scc/run_*.sh` has `BASE` (project folder) at the top and finds the scripts through `REPO`
(default `~/pericyte-cutrun-rnaseq-integration`; override with `qsub -v REPO=/path`).

## Key choices

- **Samples:** WT only for now (4 RNA-seq replicates per cell type; all 4 ncPC replicates kept after QC, with a
  leave-one-out column showing which calls depend on a single replicate). NeuralCrest is excluded from the
  integration until its new CUT&RUN data are in; KMT2D-KO and primary cells are not used yet.
- **RNA-seq:** provider featureCounts counts (UMI-deduplicated, fractional multi-mapper counts) used as they are;
  ERCC removed; edgeR filterByExpr + TMM + quasi-likelihood; DEG = FDR < 0.05 and |log2FC| >= 1.
- **Promoters:** TSS ± 2.5 kb of the MANE Select transcript (NCBI MANE v1.5, matched by Ensembl gene ID to the
  Ensembl 92 GTF); the GTF gene start missed the main TSS of 2,560 genes by > 2.5 kb.
- **Chromatin:** one CUT&RUN sample per cell type and mark, so chromatin calls are descriptive (peak presence and
  normalised signal change); statistics come from the RNA-seq replicates.
- **TFs:** motifs from histone-mark regions suggest TF families, not binding; DoRothEA regulons (Garcia-Alonso et al. 2019) used for activity. 09b reads `dorothea_hs.rda` (from the dorothea Bioconductor package, `data/dorothea_hs.rda`; not included here).
- **Gene sets:** MSigDB 7.5.1 (Hallmark, GO BP, Reactome) via msigdbr, by Ensembl ID.

## Citation

Code: this repository (cite the commit or release used) and
cutrun-histone v1.1.1 (https://github.com/pushpinder-bu/cutrun-histone). Tools: see [CITATIONS.md](CITATIONS.md).

## License

MIT (code only).
