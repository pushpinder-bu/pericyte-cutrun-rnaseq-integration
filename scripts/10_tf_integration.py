#!/usr/bin/env python3
"""
10_tf_integration.py - combine HOMER motif enrichment (09a) with RNA-seq (TF expression, DE, TF activity from 09b)
and the TF genes' own promoter chromatin, to rank candidate TFs behind ncPC vs mesPC (and Mesoderm vs mesPC)
differences.

Inputs
  Motifs/<run>/knownResults.txt (+ homerResults/motifN.motif for de novo) from 09a_motifs_homer.qsub
    genome_<cell>_<mark>                       : all regions of a cell type vs GC-matched random genome
    diff_<A>_specific_vs_<B>_<mark>            : regions in A without a B peak, vs A regions shared with B
  DE/DE_ncPC_vs_mesPC.tsv, DE/DE_Mesoderm_vs_mesPC.tsv, DE/logCPM_TMM_WT.tsv           (03_de_edger.R)
  TF_activity/tf_activity_comparisons.tsv                                              (09b_tf_activity.R)
  Promoter_state_vs_expression_MANE/promoter_state_expression_per_gene.tsv             (02, MANE promoters)

Motif -> TF gene: HOMER motif names are mapped to human gene symbols (direct symbol match, then an alias/family
  table below). A motif shared by a TF family (e.g. AP-1, TEAD, NF1) is linked to all family members; the member
  with the highest expression in the cell type with the regions is shown as 'best_TF'.

Candidate TFs (differential runs, A-specific regions):
  motif enriched: HOMER q <= 0.05 and >= 1.2-fold over background
  'Strong'    = motif enriched + TF expressed in A (mean CPM >= 1) + (TF RNA higher in A [FDR < 0.05] or
                TF target activity higher in A [padj < 0.05])
  'Supported' = motif enriched + TF expressed in A
  'Motif only'= motif enriched but no family member expressed in A (unlikely to act there)

Usage: python3 10_tf_integration.py <Motifs dir> <RNA_Seq dir (with DE/, TF_activity/, Promoter_state_vs_expression_MANE/)> <outdir>
"""
import sys, os, re, glob
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

motif_dir, rna_dir, outdir = sys.argv[1:4]
os.makedirs(outdir, exist_ok=True)
RNAG = {"Mesoderm": "Mesoderm", "mesPericyte": "mesPC", "ncPericyte": "ncPC"}
SHORT = {"Mesoderm": "Meso", "mesPericyte": "mesPC", "ncPericyte": "ncPC"}
MARKS = {"H3K4me3": "K4", "H3K27me3": "K27"}
# (A, B) -> (DE contrast, sign to express as A vs B)
CONTRAST = {("ncPericyte", "mesPericyte"): ("ncPC_vs_mesPC", 1), ("mesPericyte", "ncPericyte"): ("ncPC_vs_mesPC", -1),
            ("Mesoderm", "mesPericyte"): ("Mesoderm_vs_mesPC", 1), ("mesPericyte", "Mesoderm"): ("Mesoderm_vs_mesPC", -1)}
Q_MAX, FOLD_MIN, CPM_MIN = 0.05, 1.2, 1.0

# ---------------- RNA ----------------
lc = pd.read_csv(f"{rna_dir}/DE/logCPM_TMM_WT.tsv", sep="\t").drop_duplicates("gene_name").set_index("gene_name")
cpm = 2 ** lc.drop(columns="gene_id")
meancpm = pd.DataFrame({g: cpm.filter(regex=f"^{g}_").mean(axis=1) for g in ["Mesoderm", "mesPC", "ncPC"]})
de = {c: pd.read_csv(f"{rna_dir}/DE/DE_{c}.tsv", sep="\t").drop_duplicates("gene_name").set_index("gene_name")
      for c in ["ncPC_vs_mesPC", "Mesoderm_vs_mesPC"]}
act = pd.read_csv(f"{rna_dir}/TF_activity/tf_activity_comparisons.tsv", sep="\t")
act = {c: d.set_index("TF") for c, d in act.groupby("comparison")}
st = pd.read_csv(f"{rna_dir}/Promoter_state_vs_expression_MANE/promoter_state_expression_per_gene.tsv", sep="\t")
st = st.drop_duplicates("gene").set_index("gene")
# symbol universe: expressed genes (in the edgeR table) + every protein-coding gene with a MANE promoter, so a TF
# filtered out as not expressed is still recognised (and reported as not expressed) instead of 'not mapped'
GENES = set(meancpm.index) | set(st.index)
meancpm = meancpm.reindex(sorted(GENES)).fillna(0.0)

# ---------------- motif name -> genes ----------------
FAM = {
    "AP-1": "FOS FOSB FOSL1 FOSL2 JUN JUNB JUND", "JUN-AP1": "JUN", "FRA1": "FOSL1", "FRA2": "FOSL2", "FOSL2": "FOSL2",
    "AP-2GAMMA": "TFAP2C", "AP-2ALPHA": "TFAP2A", "TFAP2": "TFAP2A TFAP2B TFAP2C",
    "NF1": "NFIA NFIB NFIC NFIX", "NF1-HALFSITE": "NFIA NFIB NFIC NFIX", "TEAD": "TEAD1 TEAD2 TEAD3 TEAD4",
    "CARG": "SRF", "GRE": "NR3C1", "ARE": "AR", "PR": "PGR", "ERE": "ESR1", "CRE": "CREB1 ATF1", "RONIN": "THAP11",
    "NRF": "NRF1", "BMYB": "MYBL2", "OCT4": "POU5F1", "OCT2": "POU2F2", "OCT6": "POU3F1", "OCT11": "POU2F3",
    "BRN1": "POU3F3", "BRN2": "POU3F2", "PIT1": "POU1F1", "LXRE": "NR1H3 NR1H2", "NUR77": "NR4A1", "SF1": "NR5A1",
    "LRH1": "NR5A2", "THRB": "THRB", "TR4": "NR2C2", "EAR2": "NR2F6", "COUP-TFII": "NR2F2", "PPARE": "PPARG",
    "ERRA": "ESRRA", "ERRG": "ESRRG", "HRE": "HSF1", "HIF-1A": "HIF1A", "HIF-1B": "ARNT", "HIF2A": "EPAS1",
    "BMAL1": "ARNTL BMAL1", "CEBP": "CEBPA CEBPB CEBPD", "CHOP": "DDIT3", "NRF2": "NFE2L2", "NF-E2": "NFE2",
    "STAT5": "STAT5A STAT5B", "ISRE": "IRF9 STAT1 STAT2", "T1ISRE": "IRF9 STAT1 STAT2", "BLIMP1": "PRDM1",
    "EKLF": "KLF1", "PU.1": "SPI1", "PU1": "SPI1", "SPIB": "SPIB", "RUNX": "RUNX1 RUNX2 RUNX3", "RUNX-AML": "RUNX1",
    "AML1": "RUNX1", "TBET": "TBX21", "BRACHYURY": "TBXT T", "P53": "TP53", "P63": "TP63", "P73": "TP73",
    "NFAT": "NFATC1 NFATC2 NFATC3 NFATC4 NFAT5", "ZIC": "ZIC1 ZIC2 ZIC3", "GLI": "GLI1 GLI2 GLI3",
    "HNF1": "HNF1A HNF1B", "HNF6": "ONECUT1", "NFY": "NFYA NFYB NFYC", "KAISO": "ZBTB33", "BORIS": "CTCFL",
    "REST-NRSF": "REST", "TATA-BOX": "TBP", "C-MYC": "MYC", "N-MYC": "MYCN", "MYOD": "MYOD1", "MYOG": "MYOG",
    "SLUG": "SNAI2", "SNAIL1": "SNAI1", "HEB": "TCF12", "E2A": "TCF3", "EBF": "EBF1 EBF2 EBF3",
    "NFKB-P65": "RELA", "NFKB-P65-REL": "RELA REL", "NFKB-P50,P52": "NFKB1 NFKB2", "NFKB": "NFKB1 RELA",
    "RFX": "RFX1 RFX2 RFX3 RFX5", "X-BOX": "RFX1 RFX2 RFX3", "TWIST": "TWIST1 TWIST2", "E-BOX": "", "ETS": "",
    "GATA": "GATA2 GATA3 GATA4 GATA6", "MEF2": "MEF2A MEF2C MEF2D", "SMAD": "SMAD2 SMAD3 SMAD4",
    "NANOG": "NANOG", "SOX": "", "HOX": "", "ZNF": "", "UNKNOWN": "", "GFY": "", "GFX": "", "INITIATOR": "",
    "STAT3+IL21": "STAT3", "SMAD2": "SMAD2", "PAX3:FKHR": "PAX3 FOXO1", "EWS:FLI1": "FLI1", "EWS:ERG": "ERG",
    "TLX?": "TLX1", "IRF": "IRF1 IRF2 IRF3 IRF4 IRF5 IRF7 IRF8 IRF9", "PU.1-IRF": "SPI1 IRF8", "PU.1:IRF8": "SPI1 IRF8",
    "SCL": "TAL1", "RORA": "RORA", "RAR:RXR": "RARA RXRA", "MOUSE_RECOMBINATION_HOTSPOT": "",
    "E2F": "E2F1 E2F2 E2F3 E2F4 E2F5 E2F6", "RXR": "RXRA RXRB RXRG", "SREBP1A": "SREBF1", "SREBP2": "SREBF2", "TCFL2": "TCF7L2",
    "LRF": "ZBTB7A", "AP4": "TFAP4", "BAPX1": "NKX3-2", "REVERB": "NR1D1 NR1D2", "RORGT": "RORC", "RORG": "RORC", "FXR": "NR1H4",
    "ZAC1": "PLAGL1", "AMYB": "MYBL1", "TCFCP2L1": "TFCP2L1", "RBPJ1": "RBPJ", "ZNF143|STAF": "ZNF143", "GFY-STAF": "ZNF143",
    "DMRT6": "DMRTB1", "ZFP281": "ZNF281", "CHR": "LIN54", "DUX": "DUX4", "PIT1+1BP": "POU1F1", "NPAS": "NPAS2", "MITF": "MITF", "TFE": "TFE3 TFEB TFEC", "PGR": "PGR",
}
FAM = {k: v.split() for k, v in FAM.items()}

def sym(tok):
    t = tok.strip().upper().replace(" ", "")
    if t in FAM: return [g for g in FAM[t] if g in GENES] if FAM[t] else []
    m = re.match(r"^NKX(\d)\.(\d)$", t)
    if m: t = f"NKX{m.group(1)}-{m.group(2)}"
    if t in GENES: return [t]
    for suf in ("-HALFSITE", "-DR1", "-DR4", "-IR3", "+IL21"):
        if t.endswith(suf) and t[: -len(suf)] in GENES: return [t[: -len(suf)]]
    return None

def motif_genes(name):
    raw = name.split("/")[0]
    base = raw.split("(")[0].strip()
    fam = raw[raw.find("(") + 1: raw.rfind(")")] if "(" in raw else ""
    if base.upper() in ("TCF4", "TCF3") and "HMG" in fam.upper():           # HOMER Tcf3/Tcf4(HMG) = TCF7L1/TCF7L2
        return ["TCF7L2"] if base.upper() == "TCF4" else ["TCF7L1"], base, fam
    g = sym(base)
    if g is None:
        g = []
        for part in re.split(r"[:,]|(?<=[A-Za-z0-9])-(?=[A-Za-z])", base):
            s = sym(part)
            if s: g += s
    return sorted(set(g)), base, fam

def best_member(genes, grp):
    if not genes: return ""
    v = meancpm.reindex(genes)[grp].fillna(0)
    return v.idxmax()

def rna_cols(genes, A, B):
    """annotation of the best-expressed member, expressed as A vs B"""
    ga, gb = RNAG[A], RNAG[B]; best = best_member(genes, ga)
    out = {"TF_genes": ",".join(genes), "best_TF": best}
    if not best: return out
    out[f"CPM_{ga}"] = round(meancpm.at[best, ga], 2) if best in meancpm.index else np.nan
    out[f"CPM_{gb}"] = round(meancpm.at[best, gb], 2) if best in meancpm.index else np.nan
    out["expressed_members"] = ",".join([g for g in genes if g in meancpm.index and meancpm.at[g, ga] >= CPM_MIN])
    if (A, B) in CONTRAST:
        c, s = CONTRAST[(A, B)]; d = de[c]
        if best in d.index:
            out["RNA_log2FC_A_vs_B"] = round(s * d.at[best, "log2FC"], 3); out["RNA_FDR"] = d.at[best, "FDR"]
        a = act[c]
        if best in a.index:
            out["activity_A_vs_B"] = round(s * a.at[best, "activity"], 3); out["activity_padj"] = a.at[best, "padj"]
    for ct in (A, B):
        col = f"state_{ct}"
        if best in st.index and col in st.columns: out[f"promoter_{SHORT[ct]}"] = st.at[best, col]
    return out

# ---------------- parse HOMER ----------------
def read_known(path):
    k = pd.read_csv(path, sep="\t")
    k.columns = ["motif", "consensus", "p", "logP", "q", "n_target", "pct_target", "n_bg", "pct_bg"][: len(k.columns)] + list(k.columns[9:])
    for c in ("pct_target", "pct_bg"): k[c] = k[c].astype(str).str.rstrip("%").astype(float)
    k["neglog10P"] = -k["logP"] / np.log(10)
    k["fold"] = (k.pct_target / k.pct_bg.replace(0, np.nan)).round(2)
    return k

def read_denovo(d):
    rows = []
    for f in sorted(glob.glob(f"{d}/homerResults/motif*.motif"), key=lambda x: int(re.findall(r"motif(\d+)", x)[0])):
        if re.search(r"(similar|RV)", f): continue
        h = open(f).readline().rstrip("\n").split("\t")
        bg = re.search(r"BestGuess:(.*)\(([\d.]+)\)$", h[1])
        stats = dict(re.findall(r"([TBP]):([^,]+)", h[5])) if len(h) > 5 else {}
        rows.append({"rank": int(re.findall(r"motif(\d+)", f)[0]), "consensus": h[0].lstrip(">"),
                     "best_match": bg.group(1) if bg else "", "match_score": float(bg.group(2)) if bg else np.nan,
                     "logP": float(h[3]), "target": stats.get("T", ""), "background": stats.get("B", "")})
    return pd.DataFrame(rows)

runs = sorted(d for d in glob.glob(f"{motif_dir}/*/") if os.path.exists(f"{d}/knownResults.txt"))
print(f"{len(runs)} HOMER runs found")
known, denovo, cands = [], [], []
for d in runs:
    run = os.path.basename(d.rstrip("/"))
    m1 = re.match(r"genome_(\w+?)_(H3K\w+)$", run); m2 = re.match(r"diff_(\w+?)_specific_vs_(\w+?)_(H3K\w+)$", run)
    if m1: kind, A, B, mark = "genome", m1.group(1), None, m1.group(2)
    elif m2: kind, A, B, mark = "diff", m2.group(1), m2.group(2), m2.group(3)
    else: continue
    k = read_known(f"{d}/knownResults.txt")
    ann = [dict(zip(("TF_genes_all", "motif_base", "motif_family"), motif_genes(n))) for n in k.motif]
    k["motif_name"] = [a["motif_base"] for a in ann]; k["motif_family"] = [a["motif_family"] for a in ann]
    gl = [a["TF_genes_all"] for a in ann]
    if kind == "diff":
        R = pd.DataFrame([rna_cols(g, A, B) for g in gl])
    else:
        R = pd.DataFrame([{"TF_genes": ",".join(g), "best_TF": best_member(g, RNAG[A]),
                           f"CPM_{RNAG[A]}": round(meancpm.at[best_member(g, RNAG[A]), RNAG[A]], 2) if g else np.nan} for g in gl])
    k = pd.concat([k.reset_index(drop=True), R], axis=1)
    k.insert(0, "run", run); k.insert(1, "kind", kind); k.insert(2, "mark", mark); k.insert(3, "regions_in", A); k.insert(4, "vs", B or "genome background")
    k["enriched"] = (k.q <= Q_MAX) & (k.fold >= FOLD_MIN)
    known.append(k)
    dn = read_denovo(d)
    if len(dn):
        dn.insert(0, "run", run)
        g2 = [motif_genes(n)[0] for n in dn.best_match]
        dn["TF_genes"] = [",".join(g) for g in g2]; dn["best_TF"] = [best_member(g, RNAG[A]) for g in g2]
        dn["CPM_best_TF_in_" + "regions_cell"] = [round(meancpm.at[b, RNAG[A]], 2) if b else np.nan for b in dn.best_TF]
        denovo.append(dn)
    if kind == "diff":
        e = k[k.enriched].copy()
        ga = RNAG[A]
        e["TF_expressed_in_A"] = e.get(f"CPM_{ga}", pd.Series(np.nan, index=e.index)).fillna(0) >= CPM_MIN
        up_rna = (e.get("RNA_log2FC_A_vs_B", 0).fillna(0) > 0) & (e.get("RNA_FDR", 1).fillna(1) < 0.05)
        up_act = (e.get("activity_A_vs_B", 0).fillna(0) > 0) & (e.get("activity_padj", 1).fillna(1) < 0.05)
        e["RNA_higher_in_A"] = up_rna; e["activity_higher_in_A"] = up_act
        e["tier"] = np.where(e.best_TF == "", "Motif not mapped to a gene",
                    np.where(~e.TF_expressed_in_A, "Motif only (TF not expressed)",
                    np.where(up_rna | up_act, "Strong", "Supported")))
        cands.append(e)

known = pd.concat(known, ignore_index=True) if known else pd.DataFrame()
denovo = pd.concat(denovo, ignore_index=True) if denovo else pd.DataFrame()
cands = pd.concat(cands, ignore_index=True) if cands else pd.DataFrame()
known.to_csv(f"{outdir}/homer_known_all_runs_annotated.tsv", sep="\t", index=False)
denovo.to_csv(f"{outdir}/homer_denovo_all_runs.tsv", sep="\t", index=False)

# candidate TFs: one row per run x best_TF (best motif kept)
TIER_ORDER = {"Strong": 0, "Supported": 1, "Motif only (TF not expressed)": 2, "Motif not mapped to a gene": 3}
if len(cands):
    cands["tier_rank"] = cands.tier.map(TIER_ORDER)
    cands = cands.sort_values(["run", "tier_rank", "neglog10P"], ascending=[True, True, False])
    keyed = cands[cands.best_TF != ""].drop_duplicates(["run", "best_TF"])
    keep = ["run", "mark", "regions_in", "vs", "tier", "best_TF", "TF_genes", "expressed_members", "motif", "consensus",
            "neglog10P", "q", "pct_target", "pct_bg", "fold"] + [c for c in keyed.columns if c.startswith("CPM_")] + \
           ["RNA_log2FC_A_vs_B", "RNA_FDR", "activity_A_vs_B", "activity_padj"] + [c for c in keyed.columns if c.startswith("promoter_")]
    keyed = keyed[[c for c in keep if c in keyed.columns]]
    keyed.to_csv(f"{outdir}/candidate_TFs.tsv", sep="\t", index=False)
    print(keyed.groupby(["run", "tier"]).size().to_string())
else:
    keyed = pd.DataFrame()

# ---------------- genome overview: top motifs per cell type, per mark ----------------
gen = known[known.kind == "genome"] if len(known) else pd.DataFrame()
overview = {}
for mark in MARKS:
    g = gen[gen.mark == mark]
    if not len(g): continue
    w = g.pivot_table(index="motif", columns="regions_in", values="neglog10P", aggfunc="max")
    w = w[[c for c in ["Mesoderm", "mesPericyte", "ncPericyte"] if c in w.columns]]
    w["max"] = w.max(axis=1); w = w.sort_values("max", ascending=False).drop(columns="max")
    overview[mark] = w
    top = w.head(30)
    if len(top):
        fig, ax = plt.subplots(figsize=(6.5, 0.24 * len(top) + 1.8))
        im = ax.imshow(top.values, aspect="auto", cmap="Reds")
        ax.set_xticks(range(top.shape[1])); ax.set_xticklabels(top.columns)
        ax.set_yticks(range(len(top))); ax.set_yticklabels([s.split("/")[0][:45] for s in top.index], fontsize=7)
        plt.colorbar(im, ax=ax, label="-log10 P (HOMER known motifs)")
        ax.set_title(f"{mark} regions vs genome background: top 30 known motifs", fontsize=10)
        fig.tight_layout(); fig.savefig(f"{outdir}/Fig_genome_motifs_{mark}.png", dpi=200); plt.close(fig)

# ---------------- differential figures: top motifs per run, coloured by TF RNA change ----------------
diffk = known[known.kind == "diff"] if len(known) else pd.DataFrame()
for mark in MARKS:
    rs = sorted(diffk[diffk.mark == mark].run.unique()) if len(diffk) else []
    if not rs: continue
    fig, axes = plt.subplots(1, len(rs), figsize=(5.6 * len(rs), 7.5), squeeze=False, gridspec_kw={"wspace": 1.1})
    for ax, run in zip(axes[0], rs):
        k = diffk[(diffk.run == run)].sort_values("neglog10P", ascending=False).drop_duplicates("motif_name").head(20)[::-1]
        A, B = k.regions_in.iloc[0], k.vs.iloc[0]
        col = k.get("RNA_log2FC_A_vs_B", pd.Series(np.nan, index=k.index)).fillna(0).clip(-4, 4)
        exp = k.get(f"CPM_{RNAG[A]}", pd.Series(np.nan, index=k.index)).fillna(0) >= CPM_MIN
        y = np.arange(len(k))
        sc = ax.scatter(k.neglog10P, y, s=20 + 6 * k.pct_target, c=col, cmap="PiYG", vmin=-4, vmax=4,
                        edgecolors="black", linewidths=[0.8 if e else 0 for e in exp], alpha=[1 if e else 0.35 for e in exp])
        star = ["* " if (q <= Q_MAX and f >= FOLD_MIN) else "" for q, f in zip(k.q, k.fold)]
        ax.set_yticks(y); ax.set_yticklabels([f"{s}{n}  [{b}]" if isinstance(b, str) and b else f"{s}{n}" for s, n, b in zip(star, k.motif_name, k.best_TF)], fontsize=7)
        ax.set_xlabel("-log10 P (HOMER known motif)")
        ax.set_title(f"{SHORT[A]}-specific vs shared with {SHORT[B]}\n({mark})", fontsize=9)
    cb = fig.colorbar(sc, ax=axes[0].tolist(), shrink=0.5, pad=0.02); cb.set_label("TF RNA log2FC (regions' cell type vs other)")
    fig.suptitle(f"{mark}: motifs in cell-type-specific regions. [best-expressed TF]; size = % regions with motif; "
                 "faded = TF not expressed; * = q <= 0.05 and >= 1.2-fold", fontsize=9)
    fig.savefig(f"{outdir}/Fig_differential_motifs_{mark}.png", dpi=200, bbox_inches="tight"); plt.close(fig)

# ---------------- workbook ----------------
FONT = Font(name="Arial", size=10); BOLD = Font(name="Arial", size=10, bold=True); TITLE = Font(name="Arial", size=12, bold=True)
HFILL = PatternFill("solid", fgColor="D9E1F2")
TFILL = {"Strong": PatternFill("solid", fgColor="C6EFCE"), "Supported": PatternFill("solid", fgColor="FFF2CC")}

def write_df(ws, df, tier_col=None):
    for j, c in enumerate(df.columns, 1):
        x = ws.cell(row=1, column=j, value=str(c)); x.font = BOLD; x.fill = HFILL; x.alignment = Alignment(wrap_text=True, vertical="top")
    tj = list(df.columns).index(tier_col) + 1 if tier_col in df.columns else None
    for i, row in enumerate(df.itertuples(index=False), 2):
        for j, v in enumerate(row, 1):
            if v is None or (isinstance(v, float) and np.isnan(v)) or v == "": continue
            c = ws.cell(row=i, column=j, value=v.item() if hasattr(v, "item") else v); c.font = FONT
            if isinstance(v, (float, np.floating)) and 0 < abs(v) < 1e-3: c.number_format = "0.00E+00"
        if tj and row[tj - 1] in TFILL: ws.cell(row=i, column=tj).fill = TFILL[row[tj - 1]]
    for j, c in enumerate(df.columns, 1):
        w = max([len(str(c)) // 2 + 2] + [len(str(x)) + 2 for x in df.iloc[:200, j - 1]]) if len(df) else len(str(c)) + 2
        ws.column_dimensions[get_column_letter(j)].width = min(max(w, 9), 45)
    ws.freeze_panes = "B2"; ws.row_dimensions[1].height = 30

def sheet_name(run):
    m = re.match(r"diff_(\w+?)_specific_vs_(\w+?)_(H3K\w+)$", run)
    if m: return f"{MARKS[m.group(3)]}_{SHORT[m.group(1)]}-spec_vs_{SHORT[m.group(2)]}"[:31]
    m = re.match(r"genome_(\w+?)_(H3K\w+)$", run)
    return f"{MARKS[m.group(2)]}_{SHORT[m.group(1)]}_vs_genome"[:31]

wb = Workbook(); ws = wb.active; ws.title = "README"
readme = [
    ("Transcription-factor motifs in CUT&RUN regions, checked against RNA-seq", TITLE), ("", FONT),
    ("What was done", BOLD),
    ("1. Motif enrichment (HOMER findMotifsGenome, hg38, known vertebrate motifs + de novo). Regions: H3K4me3 = MACS2 narrow-peak summit +/- 100 bp; H3K27me3 = MACS2 broad-peak centre +/- 500 bp.", FONT),
    ("   a) 'vs_genome' sheets: all regions of one cell type vs GC-matched random genomic background (what TF motifs mark the active / repressed regions in that cell type).", FONT),
    ("   b) '-spec_vs_' sheets: regions present only in one cell type (no peak of the same mark in the other) vs that cell type's regions shared with the other. This background removes the general promoter/CpG motifs and asks what is special about the cell-type-specific regions.", FONT),
    ("2. RNA-seq for every motif's TF gene(s): mean CPM per cell type, edgeR log2FC/FDR, and TF activity (decoupleR on DoRothEA A-C regulons = do the TF's known target genes change together; 09b_tf_activity.R). Values are given as 'A vs B' = the cell type with the regions vs the other.", FONT),
    ("3. The TF gene's own promoter chromatin state (MANE promoter: H3K4me3 only / bivalent / H3K27me3 only / unmarked).", FONT),
    ("", FONT), ("Candidate tiers (Candidate_TFs sheet)", BOLD),
    ("Motif enriched = HOMER q <= 0.05 and >= 1.2-fold more frequent in the target regions than in the background.", FONT),
    ("Strong: motif enriched + TF expressed in that cell type (mean CPM >= 1) + TF RNA higher there (FDR < 0.05) and/or its targets more active there (padj < 0.05).", FONT),
    ("Supported: motif enriched + TF expressed. Motif only: no member of the motif's TF family is expressed; unlikely to act in these cells.", FONT),
    ("Motifs shared by a TF family (e.g. AP-1, TEAD, NF1, SOX, HOX) cannot tell family members apart; best_TF = the family member most expressed in that cell type, TF_genes = all members.", FONT),
    ("", FONT), ("Caveats", BOLD),
    ("1. H3K4me3 and H3K27me3 are histone marks, not TF binding. A motif enriched in marked regions suggests TFs that may help set up or read those regions; it does not show binding. ATAC-seq, H3K27ac CUT&RUN or TF CUT&RUN would be needed for that.", FONT),
    ("2. H3K4me3 sits mostly at CpG-island promoters, so the vs_genome results are dominated by general promoter motifs (SP/KLF, NRF1, ETS, NFY, YY1). The '-spec_vs_' comparisons are the informative ones.", FONT),
    ("3. H3K27me3 domains are broad and CpG-rich; motif results there are low-resolution and best read as 'which TF families' target genes are Polycomb-silenced', not as binding sites.", FONT),
    ("4. One CUT&RUN sample per cell type: 'specific' regions come from peak presence/absence and include some threshold effects; statistics come only from the motif test and the RNA-seq replicates.", FONT),
    ("5. TF activity uses DoRothEA (curated TF-target links); it is a prediction from target expression, strongest for well-studied TFs, and not all TFs are covered.", FONT),
    ("", FONT), ("Sheets", BOLD),
    ("Candidate_TFs: one row per comparison x TF, best motif, with RNA and chromatin. TF_activity: decoupleR scores for both comparisons. TF_RNA_table: all DoRothEA TFs with expression, DE, activity and promoter state. DeNovo: de novo motifs with their best known match. Other sheets: full HOMER known-motif results per run, annotated.", FONT),
]
for i, (t, f) in enumerate(readme, 1):
    c = ws.cell(row=i, column=1, value=t); c.font = f; c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 150
if len(keyed): write_df(wb.create_sheet("Candidate_TFs"), keyed, tier_col="tier")
at = pd.read_csv(f"{rna_dir}/TF_activity/tf_activity_comparisons.tsv", sep="\t")
write_df(wb.create_sheet("TF_activity"), at.sort_values(["comparison", "padj"]))
write_df(wb.create_sheet("TF_RNA_table"), pd.read_csv(f"{rna_dir}/TF_activity/tf_table_rna.tsv", sep="\t"))
if len(denovo): write_df(wb.create_sheet("DeNovo"), denovo)
cols = ["motif_name", "motif_family", "consensus", "neglog10P", "q", "pct_target", "pct_bg", "fold", "enriched", "best_TF", "TF_genes",
        "expressed_members", "CPM_Mesoderm", "CPM_mesPC", "CPM_ncPC", "RNA_log2FC_A_vs_B", "RNA_FDR", "activity_A_vs_B", "activity_padj",
        "promoter_Meso", "promoter_mesPC", "promoter_ncPC", "motif"]
order_runs = sorted(known.run.unique(), key=lambda r: (r.startswith("genome"), "H3K27" in r, r)) if len(known) else []
for run in order_runs:
    k = known[known.run == run].sort_values("neglog10P", ascending=False)
    k = k[[c for c in cols if c in k.columns]].dropna(axis=1, how="all")
    write_df(wb.create_sheet(sheet_name(run)), k)
wb.save(f"{outdir}/TF_motifs_and_RNA.xlsx")
print("written", f"{outdir}/TF_motifs_and_RNA.xlsx")
