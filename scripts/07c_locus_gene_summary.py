#!/usr/bin/env python3
"""
07c_locus_gene_summary.py - one table for a set of locus-plot genes: MANE promoter state per cell type (WT CUT&RUN)
and mean RNA CPM in WT and KMT2D KO10.4 per cell type (TMM across all samples, QC/logCPM_TMM_all_samples.tsv).

Usage (from RNA_Seq/): python3 07c_locus_gene_summary.py <regions file(s) ...> <out.tsv>
  Genes are taken from the regions files (plain gene lines and tss: lines; '# ' comment lines name the groups).
"""
import sys, re
import numpy as np, pandas as pd
*regfiles, out = sys.argv[1:]
st = pd.read_csv("Promoter_state_vs_expression_MANE/promoter_state_expression_per_gene.tsv", sep="\t").drop_duplicates("gene").set_index("gene")
lc = pd.read_csv("QC/logCPM_TMM_all_samples.tsv", sep="\t").drop_duplicates("gene_name").set_index("gene_name").drop(columns="gene_id")
cpm = 2 ** lc
GRP = ["WT_Mesoderm", "KO_Mesoderm", "WT_mesPC", "KO_mesPC", "WT_ncPC", "KO_ncPC"]
mean = {p: cpm.filter(regex=f"^{p}_\\d+$").mean(axis=1) for p in GRP}
rows, group, seen = [], "", set()
for f in regfiles:
    for line in open(f):
        line = line.rstrip("\n")
        if line.startswith("# ") and not line.startswith("# Regions") and not line.startswith("# Each"): group = line[2:]; continue
        if not line or line.startswith("#"): continue
        spec = line.split("\t")[0]
        if spec.startswith("regex:") or re.match(r"^chr\w+:", spec): continue
        g = spec[4:] if spec.startswith("tss:") else spec
        if g in seen: continue
        seen.add(g)
        r = {"group": group, "gene": g}
        for ct in ("Mesoderm", "mesPericyte", "ncPericyte"):
            r["promoter_" + ct] = st.at[g, "state_" + ct] if g in st.index else ""
        for p in GRP: r["CPM_" + p] = round(mean[p].get(g, np.nan), 2)
        rows.append(r)
pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
print("written", out, len(rows), "genes")
