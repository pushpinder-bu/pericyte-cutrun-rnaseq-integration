#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N rnaseq_02
#$ -l h_rt=01:00:00
#$ -l mem_per_core=8G
#$ -j y
# Promoter chromatin state vs expression (MANE promoters). Run after scripts/00b_mane_promoters_cutrun.qsub has finished.
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep   # edit if needed
module load R/4.4.0 2>/dev/null || true
cd "$BASE/RNA_Seq"
Rscript "$REPO/scripts/02_promoter_state_vs_expression.R" ZSJJND-expression-matrix.tsv Sample_info.csv \
        "$BASE/Overlap" "$BASE/Signal" Promoter_state_vs_expression_MANE mane
# Original promoters (GTF gene start), kept for comparison:
#   Rscript "$REPO/scripts/02_promoter_state_vs_expression.R" ZSJJND-expression-matrix.tsv Sample_info.csv "$BASE/Overlap" "$BASE/Signal" Promoter_state_vs_expression gene_start
#   Rscript "$REPO/scripts/02b_compare_promoter_definitions.R" Promoter_state_vs_expression Promoter_state_vs_expression_MANE Promoter_state_vs_expression_MANE/state_changes_vs_gene_start_promoters.tsv
