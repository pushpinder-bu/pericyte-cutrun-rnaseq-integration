#!/usr/bin/env python3
"""
06_make_share_folder.py - collect the RNA-seq / CUT&RUN integration results into one folder to share.

Reads the outputs of 01-05 (in the RNA_Seq folder) and writes <outdir>/ with:
  README.txt                                    what is where, methods in brief
  1_Differential_expression.xlsx                 edgeR DE tables + GSEA/ORA enrichment
  2_Chromatin_expression_integration.xlsx        DEGs x promoter chromatin, categories, enrichment, promoter signal
  3_Mesoderm_bivalent_resolution.xlsx            fate of Mesoderm bivalent promoters in each pericyte type
  4_QC_and_promoter_state_summary.xlsx           sample QC, replicate concordance, promoter state vs expression
  figures/                                       the key figures, numbered in reading order

Usage: python3 06_make_share_folder.py <RNA_Seq_dir> <outdir>
"""
import sys, os, shutil
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

base, outdir = sys.argv[1], sys.argv[2]
os.makedirs(os.path.join(outdir, "figures"), exist_ok=True)
P = lambda *x: os.path.join(base, *x)
rd = lambda *x: pd.read_csv(P(*x), sep="\t", low_memory=False)

FONT = Font(name="Arial", size=10); BOLD = Font(name="Arial", size=10, bold=True)
TITLE = Font(name="Arial", size=12, bold=True); HEAD_FILL = PatternFill("solid", fgColor="D9E1F2")

def add_readme(wb, title, lines):
    ws = wb.active; ws.title = "README"
    ws["A1"] = title; ws["A1"].font = TITLE
    for i, l in enumerate(lines, start=3):
        c = ws.cell(row=i, column=1, value=l); c.font = BOLD if l and l.endswith(":") else FONT
        c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.column_dimensions["A"].width = 130

def add_sheet(wb, name, df, note=None):
    ws = wb.create_sheet(name[:31]); r0 = 1
    if note:
        ws.cell(row=1, column=1, value=note).font = Font(name="Arial", size=9, italic=True); r0 = 3
    for j, col in enumerate(df.columns, start=1):
        c = ws.cell(row=r0, column=j, value=str(col)); c.font = BOLD; c.fill = HEAD_FILL
    for i, row in enumerate(df.itertuples(index=False), start=r0 + 1):
        for j, v in enumerate(row, start=1):
            if pd.isna(v): continue
            c = ws.cell(row=i, column=j, value=v.item() if hasattr(v, "item") else v); c.font = FONT
    for j, col in enumerate(df.columns, start=1):
        sample = [str(col)] + [str(x) for x in df.iloc[:200, j - 1].tolist()]
        ws.column_dimensions[get_column_letter(j)].width = min(max(len(s) for s in sample) + 2, 60)
    ws.freeze_panes = ws.cell(row=r0 + 1, column=3 if df.shape[1] > 3 else 1)
    if len(df): ws.auto_filter.ref = f"A{r0}:{get_column_letter(df.shape[1])}{r0 + len(df)}"
    return ws

def sig_sets(df, col="padj", cut=0.05):
    return df[df[col] < cut].copy()

# ---------------------------------------------------------------- 1. DE
wb = Workbook()
add_readme(wb, "Differential expression - WT Mesoderm, mesPC, ncPC (RNA-seq, 4 replicates each)", [
    "Method:",
    "edgeR quasi-likelihood: ~0 + group on the 12 WT samples (all 4 ncPC replicates kept); filterByExpr, TMM, robust dispersion.",
    "Provider counts (featureCounts, UMI-deduplicated, fractional multi-mapper counts) used as they are; ERCC spike-ins removed.",
    "DE = FDR < 0.05 and |log2FC| >= 1. log2FC > 0 = higher in the FIRST group named (ncPC or Mesoderm), < 0 = higher in mesPC.",
    "loo_support (ncPC comparison only): in how many of the 4 fits leaving out one ncPC replicate the gene stays DE (0-4).",
    "  The ncPC replicates are heterogeneous (rep 4 expresses posterior HOX genes); e.g. HOXC10/HOXA10 are DE only without rep 4.",
    "Enrichment: MSigDB 7.5.1 (Hallmark, GO BP, Reactome). GSEA (fgsea) on all tested genes ranked by sign(log2FC) x -log10(P);",
    "  ORA (over-representation) of up and down DEGs, universe = tested genes. Sheets show gene sets with FDR (padj) < 0.05;",
    "  full tables are in the tsv files of the analysis folder.",
    "",
    "Sheets:",
    "Summary                 number of DEGs per comparison",
    "ncPC_vs_mesPC_DEGs      significant genes, sorted by P value (meanCPM_ and per-sample CPM columns included)",
    "ncPC_vs_mesPC_all       all tested genes",
    "Meso_vs_mesPC_DEGs / _all   the same for Mesoderm vs mesPC",
    "HOX_genes               every HOX gene in both comparisons",
    "GSEA_* / ORA_*          enriched gene sets (FDR < 0.05); NES > 0 = higher in the first group",
])
add_sheet(wb, "Summary", rd("DE", "DE_summary.tsv"))
for cn, short in [("ncPC_vs_mesPC", "ncPC_vs_mesPC"), ("Mesoderm_vs_mesPC", "Meso_vs_mesPC")]:
    d = rd("DE", f"DE_{cn}.tsv")
    add_sheet(wb, f"{short}_DEGs", d[d.DE != "ns"])
    add_sheet(wb, f"{short}_all", d)
add_sheet(wb, "HOX_genes", rd("DE", "HOX_DE.tsv"))
for cn, short in [("ncPC_vs_mesPC", "ncPC"), ("Mesoderm_vs_mesPC", "Meso")]:
    g = pd.concat([rd("DE", "enrichment", f"GSEA_{cn}_{c}.tsv").assign(collection=c) for c in ["Hallmark", "GO_BP", "Reactome"]])
    g = sig_sets(g)[["collection", "pathway", "direction", "NES", "pval", "padj", "size", "leadingEdge_genes"]].sort_values(["collection", "padj"])
    add_sheet(wb, f"GSEA_{short}", g)
    o = pd.concat([rd("DE", "enrichment", f"ORA_{cn}_{c}.tsv").assign(collection=c) for c in ["Hallmark", "GO_BP", "Reactome"]])
    o = sig_sets(o)[["set", "collection", "pathway", "pval", "padj", "overlap", "size", "overlapGenes"]].sort_values(["set", "collection", "padj"])
    add_sheet(wb, f"ORA_{short}", o)
wb.save(os.path.join(outdir, "1_Differential_expression.xlsx"))

# ---------------------------------------------------------------- 2. integration
wb = Workbook()
add_readme(wb, "Chromatin-expression integration (promoter H3K4me3 / H3K27me3 x RNA-seq DEGs)", [
    "Comparisons (chromatin and RNA always compared within the same pair):",
    "ncPericyte vs mesPericyte  - between the two pericyte origins",
    "Mesoderm vs mesPericyte    - development (Mesoderm -> mesPericyte). NeuralCrest -> ncPericyte will follow with the new NeuralCrest data.",
    "",
    "Promoters:",
    "TSS +/- 2.5 kb of each protein-coding gene's MANE Select transcript (NCBI MANE v1.5; gene start when no MANE transcript).",
    "State per cell type: H3K4me3 only / Bivalent (both) / H3K27me3 only / Unmarked, from the CUT&RUN peaks (MACS2) and H3K27me3 domains.",
    "Signal change: normalised log2 fold change of CUT&RUN reads in the promoter (MAnorm-like normalisation on shared peaks, binomial test, BH FDR).",
    "  'higher_in_X' = |log2FC| >= 1, FDR < 0.05 and >= 2x over IgG in X. CUT&RUN has one sample per cell type, so the chromatin side is descriptive;",
    "  the statistics on expression come from the 4 RNA-seq replicates.",
    "",
    "Each DEG (FDR < 0.05, |log2FC| >= 1) is placed in one category:",
    "Chromatin-supported  promoter change agrees with the RNA change: for a gene higher in X, H3K4me3 higher (or gained) in X and/or",
    "                     H3K27me3 higher (or gained) in the other cell type. Answers e.g. 'gains H3K27me3 and switches off in ncPC'.",
    "Bivalent             bivalent in either cell type (kept separate). 'transition_*' gives the state change; 'chromatin_agreement'",
    "                     says whether its marks still agree with the RNA change (Supported / Opposite / Mixed / No change).",
    "Opposite / Mixed     promoter change against the RNA change / evidence both ways.",
    "No promoter change   no promoter mark change (likely regulated elsewhere, e.g. enhancers; cell-cycle genes are mostly here).",
    "",
    "score = |RNA log2FC| + |H3K4me3 log2FC| + |H3K27me3 log2FC| over the changes that agree with the RNA (log2 scale); lists are sorted by it.",
    "Enrichment (ORA_* sheets): each category x direction vs all RNA-tested genes with a MANE promoter; MSigDB 7.5.1; FDR < 0.05 shown.",
    "",
    "Sheets:",
    "Category_counts, Bivalent_transitions, per comparison (ncPC_ / Meso_): Supported, Bivalent, Opposite_Mixed, NoChange, All_genes, ORA,",
    "Promoter_signal_summary (number of promoters with a significant mark change), HOX_promoter_signal.",
])
add_sheet(wb, "Category_counts", rd("Integration", "category_counts.tsv").rename(columns={"Freq": "n_genes"}))
add_sheet(wb, "Bivalent_transitions", rd("Integration", "bivalent_transitions.tsv").rename(columns={"Freq": "n_genes"}))
for cn, short in [("ncPericyte_vs_mesPericyte", "ncPC"), ("Mesoderm_vs_mesPericyte", "Meso")]:
    a = rd("Integration", f"integration_{cn}_all_genes.tsv")
    d = a[a.category.notna()]
    srt = lambda x: x.sort_values(["RNA_direction", "score"], ascending=[True, False])
    add_sheet(wb, f"{short}_Supported", srt(d[d.category == "Chromatin-supported"]))
    add_sheet(wb, f"{short}_Bivalent", srt(d[d.category == "Bivalent"]))
    add_sheet(wb, f"{short}_Opposite_Mixed", srt(d[d.category.isin(["Opposite", "Mixed"])]))
    add_sheet(wb, f"{short}_NoChange", srt(d[d.category == "No promoter change"]))
    add_sheet(wb, f"{short}_All_genes", a, note="All RNA-tested genes with a MANE promoter; DEGs first (category filled), then non-DE genes.")
    o = rd("Integration", "enrichment", f"ORA_{cn}.tsv")
    o = sig_sets(o)[["list", "collection", "pathway", "pval", "padj", "overlap", "size", "overlapGenes"]].sort_values(["list", "collection", "padj"])
    add_sheet(wb, f"{short}_ORA", o)
add_sheet(wb, "Promoter_signal_summary", rd("Integration", "promoter_signal", "promoter_signal_summary.tsv"))
add_sheet(wb, "HOX_promoter_signal", rd("Integration", "promoter_signal", "HOX_promoter_signal.tsv"),
          note="Normalised log2 FC of promoter signal, first cell type / mesPericyte; empty = no peak in either cell type.")
wb.save(os.path.join(outdir, "2_Chromatin_expression_integration.xlsx"))

# ---------------------------------------------------------------- 3. bivalent
wb = Workbook()
add_readme(wb, "Fate of Mesoderm bivalent promoters in mesPericytes and ncPericytes", [
    "Start set: protein-coding genes whose MANE promoter is bivalent (H3K4me3 + H3K27me3) in Mesoderm.",
    "Fate in each pericyte type: Active (H3K4me3 only), Bivalent (kept), Repressed (H3K27me3 only), Unmarked (both lost).",
    "Note: mesPericytes derive from Mesoderm; ncPericytes derive from Neural Crest, so for ncPericytes Mesoderm is a reference",
    "  state rather than the direct precursor. The NeuralCrest -> ncPericyte view will be added with the new NeuralCrest data.",
    "Expression: edgeR QL (12 WT samples), mesPC vs Mesoderm and ncPC vs Mesoderm; up/down = FDR < 0.05 and |log2FC| >= 1.",
    "Enrichment: ORA of each fate group against all Mesoderm-bivalent genes (what is special within the bivalent set); MSigDB 7.5.1, FDR < 0.05.",
    "",
    "Sheets:",
    "Fate_summary      per pericyte type: genes per fate, how many go up/down in RNA vs Mesoderm, median log2FC",
    "Fate_matrix       mesPericyte fate (rows) x ncPericyte fate (columns)",
    "Fate_groups       counts for the combined groups (e.g. 'Active in mesPC, Repressed in ncPC')",
    "Genes             every Mesoderm-bivalent gene with its fates, CPM in the 3 cell types, RNA changes and promoter signal",
    "Divergent         genes resolved in opposite directions in the two pericyte types",
    "Enrichment        enriched gene sets per fate group",
])
add_sheet(wb, "Fate_summary", rd("Bivalent_resolution", "fate_summary.tsv"))
add_sheet(wb, "Fate_matrix", rd("Bivalent_resolution", "fate_matrix_mesPC_x_ncPC.tsv"))
add_sheet(wb, "Fate_groups", rd("Bivalent_resolution", "fate_groups.tsv").rename(columns={"Freq": "n_genes"}))
g = rd("Bivalent_resolution", "Mesoderm_bivalent_genes_fates.tsv")
add_sheet(wb, "Genes", g)
add_sheet(wb, "Divergent", g[g.group.isin(["Active in mesPC, Repressed in ncPC", "Repressed in mesPC, Active in ncPC"])])
e = rd("Bivalent_resolution", "enrichment_fate_groups.tsv")
add_sheet(wb, "Enrichment", sig_sets(e)[["gene_group", "collection", "pathway", "pval", "padj", "overlap", "size", "overlapGenes"]].sort_values(["gene_group", "collection", "padj"]))
wb.save(os.path.join(outdir, "3_Mesoderm_bivalent_resolution.xlsx"))

# ---------------------------------------------------------------- 4. QC + promoter state
wb = Workbook()
add_readme(wb, "RNA-seq QC and promoter state vs expression", [
    "Sample_key / Sample_metrics / Replicate_concordance: QC of all 40 libraries (only the 16 WT samples are analysed here; NeuralCrest",
    "  is left out of the integration until its new CUT&RUN data are in). Replicates are flagged, never removed automatically.",
    "Expression_by_state: expression of protein-coding genes by promoter state (MANE promoters), per cell type.",
    "Signal_vs_expression: Spearman correlation between promoter mark signal (log2 over IgG) and expression.",
    "Promoter_state_per_gene: state, CPM and promoter signal per gene and cell type.",
    "State_changes_vs_old: how many genes changed state when moving from gene-start promoters to MANE promoters.",
])
add_sheet(wb, "Sample_key", rd("QC", "sample_key.tsv"))
add_sheet(wb, "Sample_metrics", rd("QC", "sample_metrics.tsv"))
add_sheet(wb, "Replicate_concordance", rd("QC", "replicate_concordance.tsv"))
add_sheet(wb, "Expression_by_state", rd("Promoter_state_vs_expression_MANE", "expression_by_promoter_state.tsv"))
add_sheet(wb, "Signal_vs_expression", rd("Promoter_state_vs_expression_MANE", "signal_expression_spearman.tsv"))
add_sheet(wb, "Promoter_state_per_gene", rd("Promoter_state_vs_expression_MANE", "promoter_state_expression_per_gene.tsv"))
add_sheet(wb, "State_changes_vs_old", rd("Promoter_state_vs_expression_MANE", "state_changes_vs_gene_start_promoters.tsv"))
wb.save(os.path.join(outdir, "4_QC_and_promoter_state_summary.xlsx"))

# ---------------------------------------------------------------- figures
FIGS = [
    ("QC/PCA_WT_PC1_PC2.png", "01_QC_PCA_WT_samples.png"),
    ("QC/heterogeneity_WT_ncPC.png", "02_QC_ncPC_replicate_heterogeneity.png"),
    ("Promoter_state_vs_expression_MANE/Fig1_expression_by_promoter_state.png", "03_Expression_by_promoter_state.png"),
    ("Promoter_state_vs_expression_MANE/Fig2_signal_deciles_vs_expression.png", "04_Promoter_signal_vs_expression.png"),
    ("Promoter_state_vs_expression_MANE/Fig3_K4_K27_grid_expression.png", "05_H3K4me3_x_H3K27me3_grid.png"),
    ("DE/volcano_ncPC_vs_mesPC.png", "06_DE_volcano_ncPC_vs_mesPC.png"),
    ("DE/volcano_Mesoderm_vs_mesPC.png", "07_DE_volcano_Mesoderm_vs_mesPC.png"),
    ("DE/enrichment/GSEA_ncPC_vs_mesPC_Hallmark.png", "08_GSEA_Hallmark_ncPC_vs_mesPC.png"),
    ("DE/enrichment/GSEA_Mesoderm_vs_mesPC_Hallmark.png", "09_GSEA_Hallmark_Mesoderm_vs_mesPC.png"),
    ("DE/heatmap_top_DE_genes.png", "10_Heatmap_top_DEGs.png"),
    ("DE/HOX_log2FC.png", "11_HOX_RNA_log2FC.png"),
    ("Integration/Fig_categories_ncPericyte_vs_mesPericyte.png", "12_Integration_categories_ncPC_vs_mesPC.png"),
    ("Integration/Fig_categories_Mesoderm_vs_mesPericyte.png", "13_Integration_categories_Mesoderm_vs_mesPC.png"),
    ("Integration/Fig_RNA_vs_chromatin_ncPericyte_vs_mesPericyte.png", "14_RNA_vs_chromatin_ncPC_vs_mesPC.png"),
    ("Integration/Fig_RNA_vs_chromatin_Mesoderm_vs_mesPericyte.png", "15_RNA_vs_chromatin_Mesoderm_vs_mesPC.png"),
    ("Integration/enrichment/ORA_ncPericyte_vs_mesPericyte.png", "16_Integration_enrichment_ncPC_vs_mesPC.png"),
    ("Integration/enrichment/ORA_Mesoderm_vs_mesPericyte.png", "17_Integration_enrichment_Mesoderm_vs_mesPC.png"),
    ("Integration/promoter_signal/HOX_promoter_signal.png", "18_HOX_promoter_signal.png"),
    ("Bivalent_resolution/Fig1_bivalent_fates.png", "19_Bivalent_Mesoderm_fates.png"),
    ("Bivalent_resolution/Fig2_fate_matrix.png", "20_Bivalent_fate_matrix.png"),
    ("Bivalent_resolution/Fig3_fate_vs_expression_change.png", "21_Bivalent_fate_vs_expression.png"),
    ("Bivalent_resolution/Fig4_divergent_genes.png", "22_Bivalent_divergent_genes.png"),
]
# locus plots (07_locus_plots.py, run on SCC), if present
if os.path.isdir(P("Locus_plots")):
    os.makedirs(os.path.join(outdir, "locus_plots"), exist_ok=True)
    for f in sorted(os.listdir(P("Locus_plots"))):
        if f.endswith((".png", ".pdf")): shutil.copy(P("Locus_plots", f), os.path.join(outdir, "locus_plots", f))
for src, dst in FIGS:
    if os.path.exists(P(src)): shutil.copy(P(src), os.path.join(outdir, "figures", dst))
    else: print("missing figure:", src)
README = """RNA-seq + CUT&RUN results: WT Mesoderm, mesPericyte (mesPC) and ncPericyte (ncPC)
==================================================================================

What was done (as agreed):
1. Differential expression, ncPC vs mesPC and Mesoderm vs mesPC, with pathway enrichment  -> 1_Differential_expression.xlsx
2. Chromatin changes linked to expression changes, for the same pairs                       -> 2_Chromatin_expression_integration.xlsx
3. Mesoderm bivalent genes followed into each pericyte type                                -> 3_Mesoderm_bivalent_resolution.xlsx
   QC and promoter state vs expression (supporting)                                       -> 4_QC_and_promoter_state_summary.xlsx
Every workbook opens on a README sheet explaining its sheets and columns. Figures are in figures/, numbered in reading order.

Data and key choices:
- RNA-seq: 4 WT replicates per cell type (all 4 ncPC replicates kept; they are heterogeneous, see figure 02).
  edgeR quasi-likelihood; DEG = FDR < 0.05 and |log2FC| >= 1.
- CUT&RUN: one sample per cell type and mark (H3K4me3, H3K27me3, IgG). NeuralCrest is left out until the new data arrive.
- Promoter = TSS +/- 2.5 kb of each protein-coding gene's MANE Select transcript.
- Gene sets: MSigDB 7.5.1 (Hallmark, GO Biological Process, Reactome).
- Chromatin calls are descriptive (single CUT&RUN sample per cell type); statistics on expression come from the RNA replicates.

Figures:
01-02  RNA-seq QC (PCA; ncPC replicate heterogeneity)
03-05  promoter chromatin state / signal vs expression
06-11  differential expression (volcano plots, Hallmark GSEA, top DEGs heatmap, HOX genes)
12-17  chromatin-expression integration (categories, RNA vs chromatin change, enrichment per category)
18     HOX promoters: H3K4me3 / H3K27me3 signal change vs mesPC
19-22  fate of Mesoderm bivalent promoters in mesPC and ncPC

locus_plots/ (PNG + PDF): genome-browser-style views - H3K4me3 and H3K27me3 coverage per cell type (IgG as a grey line,
peaks/domains as black bars), gene models, and RNA-seq CPM of the genes in the region (bar = mean, dots = replicates).
The four HOX clusters, plus examples of each kind of result (neural crest genes up in ncPC, a divergent bivalent gene,
genes switched off/on from Mesoderm to mesPC, a bivalent-to-active gene, and a DE gene without promoter change).
Any gene or region can be plotted the same way on request.
"""
with open(os.path.join(outdir, "README.txt"), "w") as fh: fh.write(README)
print("Done:", outdir)
