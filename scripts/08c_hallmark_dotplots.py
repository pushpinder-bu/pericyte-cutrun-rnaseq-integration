#!/usr/bin/env python3
"""
08c_hallmark_dotplots.py - dot plots of the Hallmark enrichment of the promoter-state gene lists
(08_promoter_state_gene_lists.R; 'Enrichment' sheet of Differential_peaks_pericytes_v2.xlsx).

Note: this is over-representation (one-sided hypergeometric test of each gene list), not GSEA ranking.
Dots = gene sets with BH padj < 0.05 (the same rows as the workbook's Enrichment sheet).

Outputs (one comparison):
  Hallmark_dotplot_<comp>_all_lists.png/pdf : every list in workbook column order on x, significant Hallmark sets on y;
                                             size = genes in overlap, colour = -log10 padj, label = fold enrichment
  Hallmark_dotplot_<comp>_<list>.png/pdf    : one per list with >= 1 significant set; x = fold enrichment
  Hallmark_<comp>_table.tsv                 : the plotted rows

Usage: python3 08c_hallmark_dotplots.py <gene_state_lists_MANE dir> <outdir> [ncPC_vs_mesPC|Meso_vs_mesPC]
"""
import sys, os, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

d, outdir = sys.argv[1:3]
comp = sys.argv[3] if len(sys.argv) > 3 else "ncPC_vs_mesPC"
os.makedirs(outdir, exist_ok=True)
A, B = {"ncPC_vs_mesPC": ("ncPericyte", "mesPericyte"), "Meso_vs_mesPC": ("Mesoderm", "mesPericyte")}[comp]
TITLE = f"{A} vs {B}"
ORDER = ["H3K4me3 | common", f"H3K4me3 | {A}_only", f"H3K4me3 | {B}_only", "H3K27me3 | common", f"H3K27me3 | {A}_only",
         f"H3K27me3 | {B}_only", f"Switch | H3K4me3 in {A}, H3K27me3 in {B}", f"Switch | H3K27me3 in {A}, H3K4me3 in {B}",
         "Bivalent in both"] + [f"Bivalent in {A} only | {B}: {s}" for s in ("H3K4me3 only", "H3K27me3 only", "unmarked")] + \
        [f"Bivalent in {B} only | {A}: {s}" for s in ("H3K4me3 only", "H3K27me3 only", "unmarked")]

enr = pd.read_csv(f"{d}/enrichment_gene_state_lists.tsv", sep="\t")
cnt = pd.read_csv(f"{d}/gene_state_list_counts.tsv", sep="\t")
cnt = cnt[cnt.comparison == comp].set_index("list").N
h = enr[(enr.comparison == comp) & (enr.collection == "Hallmark")].copy()
tested = set(h.list)
h = h[h.padj_BH < 0.05].copy()
h["set"] = h.term.str.replace("^HALLMARK_", "", regex=True).str.replace("_", " ")
h["mlog10padj"] = -np.log10(h.padj_BH.clip(lower=1e-300))
h.to_csv(f"{outdir}/Hallmark_{comp}_table.tsv", sep="\t", index=False)

def short(l):
    return l.replace(" | ", "\n").replace(", ", ",\n").replace("_only", " only")

# ---------- overview: all lists ----------
lists = ORDER
terms = (h.groupby("set").mlog10padj.max().sort_values(ascending=True)).index.tolist()
# order terms by the first list in which they are significant, then strength
first = {t: min(lists.index(l) for l in h[h.set == t].list) for t in terms}
terms = sorted(terms, key=lambda t: (-first[t], h[h.set == t].mlog10padj.max()))
xi = {l: i for i, l in enumerate(lists)}; yi = {t: i for i, t in enumerate(terms)}
CAP = 10   # colour scale capped at padj 1e-10 so the very strong H3K4me3-common sets do not wash out the rest
h["col"] = h.mlog10padj.clip(upper=CAP)
fig, ax = plt.subplots(figsize=(0.62 * len(lists) + 4.2, 0.27 * len(terms) + 3.2))
for i, l in enumerate(lists):
    if l not in tested:
        ax.axvspan(i - 0.5, i + 0.5, color="0.93", zorder=0)
sc = ax.scatter([xi[l] for l in h.list], [yi[t] for t in h.set], s=12 + 4.5 * h.overlap, c=h.col,
                cmap="viridis_r", vmin=1.3, vmax=CAP, edgecolors="black", linewidths=0.4, zorder=3)
ax.set_xticks(range(len(lists)))
ax.set_xticklabels([f"{short(l)}\n(n = {int(cnt.get(l, 0)):,})" for l in lists], rotation=90, fontsize=6.3)
ax.set_yticks(range(len(terms))); ax.set_yticklabels(terms, fontsize=7)
ax.set_xlim(-0.6, len(lists) - 0.4); ax.set_ylim(-0.7, len(terms) - 0.3)
ax.grid(color="0.88", linewidth=0.5, zorder=0); ax.set_axisbelow(True)
for x in (2.5, 5.5, 7.5, 8.5, 11.5): ax.axvline(x, color="0.6", linewidth=0.6)
cb = fig.colorbar(sc, ax=ax, shrink=0.45, pad=0.02, extend="max"); cb.set_label("-log10 BH padj (capped at 10)", fontsize=7); cb.ax.tick_params(labelsize=6)
sizes = [5, 20, 50]
ax.legend(handles=[Line2D([], [], marker="o", linestyle="", markerfacecolor="0.7", markeredgecolor="black", markeredgewidth=0.4,
                          markersize=np.sqrt(12 + 4.5 * s), label=f"{s} genes") for s in sizes],
          title="genes in overlap", fontsize=6.5, title_fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
ax.set_title(f"Hallmark enrichment of promoter-state gene lists: {TITLE}\n"
             "over-representation (hypergeometric), sets with BH padj < 0.05. White column without dots = tested, nothing significant; "
             "grey column = too few genes to test", fontsize=8.5, loc="left")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(f"{outdir}/Hallmark_dotplot_{comp}_all_lists.{ext}", dpi=200, bbox_inches="tight")
plt.close(fig)

# ---------- one plot per list ----------
for l in lists:
    s = h[h.list == l].sort_values("fold_enrichment")
    if not len(s): continue
    fig, ax = plt.subplots(figsize=(6.4, 0.3 * len(s) + 1.7))
    sc = ax.scatter(s.fold_enrichment, range(len(s)), s=12 + 4.5 * s.overlap, c=s.mlog10padj, cmap="viridis_r",
                    vmin=1.3, vmax=max(s.mlog10padj.max(), 2.5), edgecolors="black", linewidths=0.4, zorder=3)
    ax.set_yticks(range(len(s))); ax.set_yticklabels(s.set, fontsize=7.5)
    ax.set_ylim(-0.7, len(s) - 0.3); ax.grid(color="0.9", linewidth=0.5); ax.set_axisbelow(True)
    ax.set_xlabel("fold enrichment (observed / expected)", fontsize=8); ax.tick_params(axis="x", labelsize=7)
    ax.set_xlim(0, s.fold_enrichment.max() * 1.18)
    cb = fig.colorbar(sc, ax=ax, shrink=0.6 if len(s) > 3 else 0.9, pad=0.02); cb.set_label("-log10 BH padj", fontsize=7); cb.ax.tick_params(labelsize=6)
    for y, (k, n) in enumerate(zip(s.overlap, s.list_size)):
        ax.annotate(f"{int(k)}", (s.fold_enrichment.iloc[y], y), xytext=(7, 0), textcoords="offset points", va="center", fontsize=6, color="0.3")
    ax.set_title(f"{TITLE} | {l}  (n = {int(cnt.get(l, 0)):,} genes)\nHallmark, padj < 0.05; size and number = genes in overlap; "
                 f"background: {s.background.iloc[0]}", fontsize=7.5, loc="left")
    fig.tight_layout()
    fn = re.sub(r"[^\w]+", "_", l).strip("_")
    for ext in ("png", "pdf"):
        fig.savefig(f"{outdir}/Hallmark_dotplot_{comp}_{fn}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)
print("lists with significant Hallmark sets:", h.groupby("list").size().reindex([l for l in lists if l in set(h.list)]).to_dict())
print("lists not testable:", [l for l in lists if l not in tested])
