#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N rnaseq_03
#$ -l h_rt=02:00:00
#$ -l mem_per_core=8G
#$ -j y
# Differential expression (edgeR QL) + GSEA/ORA. Needs R packages edgeR, ggplot2, ggrepel, pheatmap,
# fgsea, msigdbr (7.5.1, for the same MSigDB version as the CUT&RUN enrichment), data.table.
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep   # edit if needed
module load R/4.4.0 2>/dev/null || true
cd "$BASE/RNA_Seq"
Rscript "$REPO/scripts/03_de_edger.R" ZSJJND-expression-matrix.tsv Sample_info.csv DE
