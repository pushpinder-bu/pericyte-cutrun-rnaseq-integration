#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N rnaseq_05_06
#$ -l h_rt=01:00:00
#$ -l mem_per_core=8G
#$ -j y
# Mesoderm bivalent resolution (05) and the folder of results to share (06). Run after run_02.sh, run_03.sh, run_04.sh.
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep   # edit if needed
module load R/4.4.0 2>/dev/null || true
cd "$BASE/RNA_Seq"
Rscript "$REPO/scripts/05_bivalent_resolution.R" ZSJJND-expression-matrix.tsv Sample_info.csv \
        Promoter_state_vs_expression_MANE/promoter_state_expression_per_gene.tsv Bivalent_resolution
python3 "$REPO/scripts/06_make_share_folder.py" . "Results_for_Sandeep_$(date +%F)"     # needs pandas + openpyxl
