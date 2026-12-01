#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N rnaseq_04
#$ -l h_rt=01:00:00
#$ -l mem_per_core=8G
#$ -j y
# Chromatin-expression integration (needs DE/ from run_03.sh and the MANE outputs of 00b_mane_promoters_cutrun.qsub).
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep   # edit if needed
module load R/4.4.0 2>/dev/null || true
cd "$BASE/RNA_Seq"
Rscript "$REPO/scripts/04_integration.R" DE "$BASE/Overlap" "$BASE/Signal" Integration
