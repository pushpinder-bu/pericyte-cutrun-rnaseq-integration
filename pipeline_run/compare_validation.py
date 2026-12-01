#!/usr/bin/env python3
"""Compare a cutrun-histone v1.1.x run with the earlier stand-alone analysis of the same samples.
Usage: python3 compare_validation.py <project_dir> <pipeline_results_dir>
Reports (does not fail): reads per sample, MACS2 peaks per sample, promoters (MANE) and gene-level calls."""
import sys, csv, os
base, res = sys.argv[1], sys.argv[2]

def tsv(path):
    with open(path) as fh: return list(csv.DictReader(fh, delimiter="\t"))
def line(t=""): print(t)

line("== 1. Final filtered reads per sample (earlier QC_summary.tsv vs pipeline qc/QC_summary.tsv)")
old = {r["sample"]: r for r in tsv(os.path.join(base, "QC_summary.tsv"))}
new = {r["sample"]: r for r in tsv(os.path.join(res, "qc", "QC_summary.tsv"))}
same = 0
for s in sorted(set(old) | set(new)):
    a = old.get(s, {}).get("final_filtered_reads"); b = new.get(s, {}).get("final_filtered_reads")
    same += a == b and a is not None
    line(f"  {s:32s} earlier {a or '-':>12s}  pipeline {b or '-':>12s}  {'identical' if a == b else 'DIFFERENT'}")
line(f"  -> {same}/{len(set(old) | set(new))} samples identical")

line(); line("== 2. MACS2 peaks per sample (earlier MACS2_peak_summary.tsv vs pipeline peaks/peak_summary.tsv, macs2 set)")
old = {r["sample"]: r for r in tsv(os.path.join(base, "MACS2_peak_summary.tsv"))}
new = {r["sample"]: r for r in tsv(os.path.join(res, "peaks", "peak_summary.tsv")) if r["peak_set"] == "macs2"}
for s in sorted(set(old) | set(new)):
    a = old.get(s, {}); b = new.get(s, {})
    line(f"  {s:32s} peaks {a.get('n_peaks', '-'):>7s} vs {b.get('n_peaks', '-'):>7s}   FRiP {a.get('FRiP', '-'):>6s} vs {b.get('frip', '-'):>6s}")
line("  (FRiP is computed slightly differently in the two versions: compare peak counts first)")

line(); line("== 3. Promoters: pipeline overlap/promoters.bed vs the MANE promoters made for the integration (Overlap/beds/promoters_mane.bed)")
pipe = {}
with open(os.path.join(res, "overlap", "promoters.bed")) as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t"); pipe[f[6]] = (f[0], f[1], f[2], f[7])
mane = {}
with open(os.path.join(base, "Overlap", "beds", "promoters_mane.bed")) as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t"); mane[f[3]] = (f[0], f[1], f[2], f[6])
common = set(pipe) & set(mane)
ident = sum(pipe[g][:3] == mane[g][:3] for g in common)
line(f"  genes: pipeline {len(pipe)}, earlier {len(mane)}, shared {len(common)}; identical coordinates {ident}/{len(common)}")
for src in sorted({v[3] for v in pipe.values()}):
    line(f"  pipeline TSS from {src}: {sum(v[3] == src for v in pipe.values())}")
print(open(os.path.join(res, "overlap", "promoters_report.txt")).read().rstrip())

line(); line("== 4. Genes with a mark at the promoter, per cell type (pipeline overlap/<mark>_genes_matrix.tsv vs Overlap/<mark>_genes_matrix_mane.tsv)")
for mark in ["H3K4me3", "H3K27me3"]:
    p = tsv(os.path.join(res, "overlap", f"{mark}_genes_matrix.tsv"))
    e = tsv(os.path.join(base, "Overlap", f"{mark}_genes_matrix_mane.tsv"))
    cells = [c for c in p[0].keys() if c not in ("gene", ".", None)] if p else []
    for c in cells:
        a = {r["gene"] for r in p if r.get(c) == "1"}
        b = {r["gene_name"] for r in e if r.get(c) == "1"}
        j = len(a & b) / max(1, len(a | b))
        line(f"  {mark:9s} {c:12s} pipeline {len(a):6d}  earlier {len(b):6d}  shared {len(a & b):6d}  Jaccard {j:.3f}")
