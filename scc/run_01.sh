#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N rnaseq_qc
#$ -l h_rt=01:00:00
#$ -l mem_per_core=8G
#$ -j y
# Run 01_qc.R on SCC:   qsub scc/run_01.sh      (or just: bash scc/run_01.sh)
# Needs R with edgeR, ggplot2, ggrepel, pheatmap. On SCC try the R module first;
# if a package is missing, use the conda env in environment.yml instead.
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep/RNA_Seq   # edit if needed
module load R/4.4.0 2>/dev/null || true
cd "$BASE"
Rscript "$REPO/scripts/01_qc.R" ZSJJND-expression-matrix.tsv Sample_info.csv QC
