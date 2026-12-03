#!/usr/bin/env python3
"""
07_locus_plots.py - genome-browser-style locus figures: CUT&RUN tracks + RNA-seq expression.

For each region it draws, top to bottom:
  * H3K4me3 coverage for each cell type (RPGC bigWigs from bamCoverage), IgG as a grey line on the same axis
  * H3K27me3 coverage for each cell type, IgG as a grey line
    (one y-scale per mark, shared across cell types, so heights are comparable; peaks / domains as bars under each track)
  * gene models from the GTF (exons collapsed per gene, arrow = strand)
  * RNA-seq: CPM of every protein-coding gene in the region, per cell type (bar = mean, dots = the 4 replicates),
    genes in genomic order
and writes a PDF and a PNG per region.

Regions (--regions file, one per line, '#' = comment; optional label after a tab):
  chr7:27090000-27250000        explicit coordinates
  TFAP2A                        a gene, +/- --flank bp around the gene body
  regex:^HOXA[0-9]+$            span of all genes matching the regex, +/- --flank (e.g. a whole HOX cluster)
  tss:FOXP2                     promoter zoom: the gene's TSS +/- --tss-flank bp (MANE Select TSS if --mane is given,
                                otherwise the GTF gene start) - useful for long genes

Optional second genotype in the RNA panel: --rna-ko-cells KO_Mesoderm,KO_mesPC,KO_ncPC (column prefixes in the
--rna table, same order as --cells) draws hatched bars next to each WT bar.

Usage (SCC):  module load python3/3.8.6 deeptools/3.5.1   # provides pyBigWig, numpy, matplotlib
  python3 07_locus_plots.py --bw-dir <BW> --gtf <chr.gtf> --peaks-dir <Overlap/beds> \
      --rna <DE/logCPM_TMM_WT.tsv> --regions <regions.txt> --out <outdir> [--cells Mesoderm,mesPericyte,ncPericyte]
"""
import argparse, os, re, sys, math
from collections import defaultdict
import numpy as np
import pyBigWig
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ap = argparse.ArgumentParser()
ap.add_argument("--bw-dir", required=True)
ap.add_argument("--gtf", required=True)
ap.add_argument("--peaks-dir", required=True, help="folder with K4_<cell>.bed and K27_domains_<cell>.bed")
ap.add_argument("--rna", required=True, help="TMM log2-CPM table: gene_id, gene_name, <cell>_<rep> columns")
ap.add_argument("--regions", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--cells", default="Mesoderm,mesPericyte,ncPericyte")
ap.add_argument("--rna-cells", default="Mesoderm,mesPC,ncPC", help="RNA column prefixes, same order as --cells")
ap.add_argument("--flank", type=int, default=20000)
ap.add_argument("--bins", type=int, default=800)
ap.add_argument("--no-igg", action="store_true")
ap.add_argument("--rna-ko-cells", default="", help="optional KO column prefixes, same order as --cells (hatched bars)")
ap.add_argument("--rna-label", default="WT", help="legend label for the --rna-cells bars")
ap.add_argument("--rna-ko-label", default="KO", help="legend label for the --rna-ko-cells bars")
ap.add_argument("--rna-note", default="TMM CPM, WT replicates", help="text for the RNA part of the figure footnote")
ap.add_argument("--mane", default="", help="MANE summary (.txt or .txt.gz) for tss: regions")
ap.add_argument("--tss-flank", type=int, default=10000)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
CELLS = a.cells.split(","); RNA_CELLS = a.rna_cells.split(",")
assert len(CELLS) == len(RNA_CELLS)
KO_CELLS = a.rna_ko_cells.split(",") if a.rna_ko_cells else []
assert not KO_CELLS or len(KO_CELLS) == len(CELLS)
COL = {"Mesoderm": "#1b9e77", "mesPericyte": "#7570b3", "ncPericyte": "#e7298a", "NeuralCrest": "#d95f02"}
MARKS = [("H3K4me3", "K4_{}.bed"), ("H3K27me3", "K27_domains_{}.bed")]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})

# ---------------- GTF: genes (protein-coding + lncRNA) with collapsed exons ----------------
genes = {}                                   # gene_id -> dict
exons = defaultdict(list)
att = lambda s, k: (re.search(k + r' "([^"]+)"', s) or [None, None])[1]
with open(a.gtf) as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "exon"): continue
        bt = att(f[8], "gene_biotype") or att(f[8], "gene_type")
        if bt not in ("protein_coding", "lncRNA", "lincRNA"): continue
        chrom = f[0] if f[0].startswith("chr") else "chr" + f[0]
        gid = att(f[8], "gene_id").split(".")[0]
        if f[2] == "gene":
            genes[gid] = dict(id=gid, name=att(f[8], "gene_name") or gid, chrom=chrom, start=int(f[3]) - 1,
                              end=int(f[4]), strand=f[6], biotype=bt)
        else:
            exons[gid].append((int(f[3]) - 1, int(f[4])))
by_name = defaultdict(list)
for g in genes.values(): by_name[g["name"]].append(g)

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out

# ---------------- MANE TSS (optional) ----------------
MANE_TSS = {}
if a.mane:
    import gzip
    op = gzip.open if a.mane.endswith(".gz") else open
    with op(a.mane, "rt") as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {k: hdr.index(k) for k in ("Ensembl_Gene", "chr_start", "chr_end", "chr_strand", "MANE_status")}
        for l in fh:
            f = l.rstrip("\n").split("\t")
            if f[ix["MANE_status"]] != "MANE Select": continue
            MANE_TSS[f[ix["Ensembl_Gene"]].split(".")[0]] = int(f[ix["chr_start"]]) - 1 if f[ix["chr_strand"]] == "+" else int(f[ix["chr_end"]])

# ---------------- regions ----------------
def parse_region(spec):
    m = re.match(r"^(chr[\w]+):([\d,]+)-([\d,]+)$", spec)
    if m: return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
    if spec.startswith("tss:"):
        hits = [h for h in by_name.get(spec[4:], []) if re.match(r"^chr([0-9]+|X|Y)$", h["chrom"])]
        if not hits: return None
        h = hits[0]; tss = MANE_TSS.get(h["id"], h["start"] if h["strand"] == "+" else h["end"])
        return h["chrom"], max(0, tss - a.tss_flank), tss + a.tss_flank
    if spec.startswith("regex:"):
        rx = re.compile(spec[6:]); hits = [g for g in genes.values() if rx.search(g["name"])]
    else:
        hits = by_name.get(spec, [])
    hits = [h for h in hits if re.match(r"^chr([0-9]+|X|Y)$", h["chrom"])]
    if not hits: return None
    chrom = max(set(h["chrom"] for h in hits), key=[h["chrom"] for h in hits].count)
    hits = [h for h in hits if h["chrom"] == chrom]
    return chrom, max(0, min(h["start"] for h in hits) - a.flank), max(h["end"] for h in hits) + a.flank

regions = []
with open(a.regions) as fh:
    for line in fh:
        line = line.strip()
        if not line or line.startswith("#"): continue
        parts = line.split("\t"); spec = parts[0]
        label = parts[1] if len(parts) > 1 else re.sub(r"^(regex|tss):\^?|\[.*$|\$", "", spec).replace("+", "")
        r = parse_region(spec)
        if r is None: print("WARNING: region not found:", spec, file=sys.stderr); continue
        regions.append((label, r))

# ---------------- peaks ----------------
def load_bed(path):
    d = defaultdict(list)
    if not os.path.exists(path): return d
    with open(path) as fh:
        for l in fh:
            f = l.split("\t")
            if len(f) >= 3: d[f[0]].append((int(f[1]), int(f[2])))
    return d
peaks = {(mk, c): load_bed(os.path.join(a.peaks_dir, pat.format(c))) for mk, pat in MARKS for c in CELLS}

# ---------------- RNA ----------------
rna_hdr, rna = None, {}
with open(a.rna) as fh:
    rna_hdr = fh.readline().rstrip("\n").split("\t")
    for l in fh:
        f = l.rstrip("\n").split("\t"); rna[f[0].split(".")[0]] = f
rep_cols = {rc: [i for i, h in enumerate(rna_hdr) if re.match("^" + re.escape(rc) + r"_\d+$", h)] for rc in RNA_CELLS + KO_CELLS}
for rc, ii in rep_cols.items():
    if not ii: print("WARNING: no RNA columns for", rc, file=sys.stderr)

# ---------------- bigWigs ----------------
def bw_path(c, mk): return os.path.join(a.bw_dir, "{}ptWTC11pt{}.bw".format(c, mk))
BW = {}
for c in CELLS:
    for mk in ["H3K4me3", "H3K27me3", "IgG"]:
        p = bw_path(c, mk)
        if os.path.exists(p): BW[(c, mk)] = pyBigWig.open(p)
        elif mk != "IgG" or not a.no_igg: print("WARNING: missing bigWig", p, file=sys.stderr)

def signal(c, mk, chrom, s, e):
    b = BW.get((c, mk))
    if b is None or chrom not in b.chroms(): return np.zeros(a.bins)
    e = min(e, b.chroms()[chrom])
    v = b.stats(chrom, s, e, type="mean", nBins=a.bins)
    return np.array([0 if x is None else x for x in v], dtype=float)

# ---------------- plotting ----------------
for label, (chrom, s, e) in regions:
    x = np.linspace(s, e, a.bins + 1); xc = (x[:-1] + x[1:]) / 2
    sig = {(c, mk): signal(c, mk, chrom, s, e) for c in CELLS for mk in ["H3K4me3", "H3K27me3", "IgG"]}
    ymax = {mk: max(1e-9, max(np.percentile(sig[(c, mk)], 99.8) for c in CELLS)) * 1.1 for mk, _ in MARKS}
    gin = sorted([g for g in genes.values() if g["chrom"] == chrom and g["end"] > s and g["start"] < e], key=lambda g: g["start"])
    pcg = [g for g in gin if g["biotype"] == "protein_coding" and g["id"] in rna]
    n_tr = len(CELLS) * len(MARKS)
    # gene rows: greedy packing so labels do not overlap
    rows = []
    for g in gin:
        lab_end = g["end"] + (e - s) * 0.012 * len(g["name"])
        for r in rows:
            if r[-1][1] < g["start"]: r.append((g, lab_end)); break
        else: rows.append([(g, lab_end)])
    n_rows = max(1, len(rows))
    hr = [1.0] * n_tr + [0.35 * n_rows + 0.3, 0.6 if KO_CELLS else 0.25, 2.2]
    fig = plt.figure(figsize=(9, 0.62 * sum(hr) + 0.8))
    gs = fig.add_gridspec(len(hr), 1, height_ratios=hr, hspace=0.12)
    k = 0
    for mk, _ in MARKS:
        for c in CELLS:
            ax = fig.add_subplot(gs[k]); k += 1
            ax.fill_between(xc, sig[(c, mk)], color=COL.get(c, "k"), linewidth=0, step="mid")
            if not a.no_igg and (c, "IgG") in BW:
                ax.plot(xc, sig[(c, "IgG")], color="0.45", linewidth=0.5, drawstyle="steps-mid")
            for ps, pe in peaks[(mk, c)].get(chrom, []):
                if pe > s and ps < e:
                    ax.add_patch(Rectangle((max(ps, s), -0.09 * ymax[mk]), min(pe, e) - max(ps, s), 0.06 * ymax[mk],
                                           color="0.15", linewidth=0, clip_on=False))
            ax.set_xlim(s, e); ax.set_ylim(-0.1 * ymax[mk], ymax[mk])
            ax.set_yticks([0, round(ymax[mk] / 1.1, 1)]); ax.tick_params(axis="y", labelsize=6, length=2)
            ax.set_xticks([]); [sp.set_visible(False) for n, sp in ax.spines.items() if n in ("top", "right", "bottom")]
            ax.text(-0.01, 0.5, "{}\n{}".format(c, mk), transform=ax.transAxes, ha="right", va="center", fontsize=6.5,
                    color=COL.get(c, "k"))
            if k == 1:
                ax.set_title("{}   {}:{:,}-{:,}  ({:.0f} kb)".format(label, chrom, s, e, (e - s) / 1000), loc="left", fontsize=9)
    # genes
    ax = fig.add_subplot(gs[k]); k += 1
    for ri, r in enumerate(rows):
        yy = -ri
        for g, _ in r:
            gs_, ge_ = max(g["start"], s), min(g["end"], e)
            colr = "0.1" if g["biotype"] == "protein_coding" else "0.55"
            ax.plot([gs_, ge_], [yy, yy], color=colr, linewidth=0.6)
            for es, ee in merge(exons.get(g["id"], [])):
                if ee > s and es < e:
                    ax.add_patch(Rectangle((max(es, s), yy - 0.25), min(ee, e) - max(es, s), 0.5, color=colr, linewidth=0))
            tss = g["start"] if g["strand"] == "+" else g["end"]
            if s <= tss <= e:
                d = (e - s) * 0.012 * (1 if g["strand"] == "+" else -1)
                ax.annotate("", xy=(tss + d, yy + 0.45), xytext=(tss, yy + 0.45),
                            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=colr, mutation_scale=5))
            if ge_ < e - (e - s) * 0.03:
                ax.text(ge_ + (e - s) * 0.003, yy, g["name"], fontsize=5.5, va="center", color=colr, style="italic", clip_on=True)
            else:   # gene runs off the right edge (e.g. promoter zoom): label inside the window, above the line
                ax.text(e - (e - s) * 0.003, yy + 0.3, g["name"], fontsize=5.5, va="bottom", ha="right", color=colr, style="italic")
    ax.set_xlim(s, e); ax.set_ylim(-n_rows + 0.4, 0.9); ax.axis("off")
    # scale bar
    ax = fig.add_subplot(gs[k]); k += 1
    span = 10 ** int(math.log10((e - s) / 4)); ax.plot([e - span, e], [0.5, 0.5], color="k", lw=1)
    ax.text(e - span / 2, 0.9, "{:g} kb".format(span / 1000), ha="center", fontsize=6); ax.set_xlim(s, e); ax.set_ylim(0, 1.2); ax.axis("off")
    # RNA panel
    ax = fig.add_subplot(gs[k])
    if pcg:
        sets = [(c, rc, False) for c, rc in zip(CELLS, RNA_CELLS)]
        if KO_CELLS:
            sets = [x for c, rc, kc in zip(CELLS, RNA_CELLS, KO_CELLS) for x in ((c, rc, False), (c, kc, True))]
        w = 0.8 / len(sets)
        for si, (c, rc, ko) in enumerate(sets):
            if not rep_cols[rc]: continue
            for gi, g in enumerate(pcg):
                vals = np.array([2 ** float(rna[g["id"]][i]) for i in rep_cols[rc]])
                xpos = gi - 0.4 + w * (si + 0.5)
                lab = (("{} {}".format(c, a.rna_ko_label if ko else a.rna_label)) if KO_CELLS else c) if gi == 0 else None
                ax.bar(xpos, vals.mean(), width=w * 0.9, color="white" if ko else COL.get(c, "k"), alpha=0.75 if not ko else 1,
                       edgecolor=COL.get(c, "k"), hatch="////" if ko else None, linewidth=0.6, label=lab)
                ax.scatter(np.full(len(vals), xpos), vals, s=3, color="k", zorder=3, linewidths=0)
        ax.set_xticks(range(len(pcg))); ax.set_xticklabels([g["name"] for g in pcg], rotation=60, ha="right", fontsize=6, style="italic")
        ax.set_yscale("symlog", linthresh=1); ax.set_ylabel("RNA CPM\n(bar = mean, dots = replicates)", fontsize=6)
        ax.legend(fontsize=6, frameon=False, ncol=3 if KO_CELLS else len(sets), loc="lower left", bbox_to_anchor=(0, 1.0))
        ax.set_xlim(-0.6, len(pcg) - 0.4); ax.tick_params(axis="y", labelsize=6)
        [ax.spines[n].set_visible(False) for n in ("top", "right")]
    else:
        ax.text(0.5, 0.5, "no protein-coding gene with RNA data in this region", ha="center", va="center", fontsize=7); ax.axis("off")
    fig.text(0.01, 0.005, "CUT&RUN: RPGC-normalised coverage (one y-scale per mark, shared across cell types); grey line = IgG; "
             "black bars = MACS2 H3K4me3 peaks / H3K27me3 domains. RNA: " + a.rna_note + ".", fontsize=5.5, color="0.3")
    fn = re.sub(r"[^\w.-]+", "_", label)
    fig.savefig(os.path.join(a.out, fn + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(a.out, fn + ".png"), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("plotted", label, "{}:{}-{}".format(chrom, s, e), "genes:", len(gin), "with RNA:", len(pcg))
