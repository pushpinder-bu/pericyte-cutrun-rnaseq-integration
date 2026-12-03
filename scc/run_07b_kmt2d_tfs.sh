#!/bin/bash -l
#$ -P crem-bioinfo
#$ -N locus_plots_kmt2d_tfs
#$ -l h_rt=01:00:00
#$ -l mem_per_core=8G
#$ -j y
# Locus figures for (1) ontogeny-specific genes that also change in KMT2D KO10.4 and (2) TFs from the motif analysis.
# RNA panel shows WT and KMT2D KO10.4 side by side (TMM CPM normalised across all samples, QC/logCPM_TMM_all_samples.tsv).
set -euo pipefail
REPO=${REPO:-$HOME/pericyte-cutrun-rnaseq-integration}   # where this repository is cloned (or: qsub -v REPO=/path ...)
BASE=/restricted/projectnb/crem-bioinfo/project_workspace/26_11_02_Sandeep   # edit if needed
module load python3/3.8.6 deeptools/3.5.1
cd "$BASE/RNA_Seq"
MANE=${MANE:-$BASE/RNA_Seq/MANE.GRCh38.v1.5.summary.txt.gz}
[ -f "$MANE" ] || MANE=/restricted/projectnb/crem-bioinfo/reference_data/REFERENCES/GRCh38/MANE/MANE.GRCh38.v1.5.summary.txt.gz
for set in kmt2d tfs; do
  python3 "$REPO/scripts/07_locus_plots.py" \
    --bw-dir "$BASE/BW" \
    --gtf /restricted/projectnb/crem-bioinfo/reference_data/REFERENCES/GRCh38/bwa/withChr/chr.gtf \
    --peaks-dir "$BASE/Overlap/beds" \
    --rna QC/logCPM_TMM_all_samples.tsv \
    --rna-cells WT_Mesoderm,WT_mesPC,WT_ncPC --rna-ko-cells KO_Mesoderm,KO_mesPC,KO_ncPC \
    --rna-label WT --rna-ko-label "KMT2D KO" \
    --rna-note "TMM CPM (normalised across all 40 samples), WT and KMT2D KO10.4, 4 replicates each" \
    --mane "$MANE" \
    --regions "$REPO/scripts/locus_regions_${set}.txt" \
    --out "Locus_plots_${set}"
done
