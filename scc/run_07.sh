#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N locus_plots
#$ -l h_rt=01:00:00
#$ -l mem_per_core=8G
#$ -j y
# Locus figures: CUT&RUN bigWigs + peaks + gene models + RNA-seq CPM, for the regions in scripts/locus_regions.txt.
# Needs RNA_Seq/DE/logCPM_TMM_WT.tsv (from 03_de_edger.R) and the scripts on SCC.
# Add any locus to locus_regions.txt (gene name, chr:start-end, or regex:<pattern>) and rerun.
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep   # edit if needed
module load python3/3.8.6 deeptools/3.5.1        # python with pyBigWig, numpy, matplotlib (same as the bamCoverage job)
cd "$BASE/RNA_Seq"
python3 "$REPO/scripts/07_locus_plots.py" \
  --bw-dir "$BASE/BW" \
  --gtf /restricted/projectnb/crem-bioinfo/reference_data/REFERENCES/GRCh38/bwa/withChr/chr.gtf \
  --peaks-dir "$BASE/Overlap/beds" \
  --rna DE/logCPM_TMM_WT.tsv \
  --regions "$REPO/scripts/locus_regions.txt" \
  --out Locus_plots
