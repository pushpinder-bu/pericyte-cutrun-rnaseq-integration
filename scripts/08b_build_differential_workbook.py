#!/usr/bin/env python3
"""
08b_build_differential_workbook.py - Differential_peaks_pericytes_v2.xlsx from the outputs of 08_promoter_state_gene_lists.R.

Every gene appears in exactly one column: genes that are bivalent in either cell type are on their own sheets
(Bivalent_*), the other marked genes on Genes_* sheets (including 'Switch' columns for genes with H3K4me3 in one
cell type and H3K27me3 in the other). Region-level numbers are taken unchanged from the first workbook.

Usage: python3 08b_build_differential_workbook.py <Gene_state_lists dir> <old Differential_peaks_pericytes.xlsx> <out.xlsx>
"""
import sys
import pandas as pd
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

d, old_xlsx, out = sys.argv[1:4]
FONT = Font(name="Arial", size=10); BOLD = Font(name="Arial", size=10, bold=True); TITLE = Font(name="Arial", size=12, bold=True)
FILL = {"marked": PatternFill("solid", fgColor="D9E1F2"), "bivalent": PatternFill("solid", fgColor="E4DFEC")}

lists = pd.read_csv(f"{d}/gene_state_lists.tsv", sep="\t")
counts = pd.read_csv(f"{d}/gene_state_list_counts.tsv", sep="\t")
enr = pd.read_csv(f"{d}/enrichment_gene_state_lists.tsv", sep="\t")
states = pd.read_csv(f"{d}/promoter_states_MANE.tsv", sep="\t")
trans = pd.read_csv(f"{d}/state_transitions_MANE.tsv", sep="\t")
COMPS = [("ncPC_vs_mesPC", "ncPericyte", "mesPericyte"), ("Meso_vs_mesPC", "Mesoderm", "mesPericyte")]
# a few gene names belong to two Ensembl genes: show those as 'NAME (ENSG...)' so each list entry is unique
dupnames = set(states.gene_name[states.gene_name.duplicated()])
lists["label"] = [f"{n} ({i})" if n in dupnames else str(n) for n, i in zip(lists.gene_name, lists.gene_id)]

def order(a, b):
    return ["H3K4me3 | common", f"H3K4me3 | {a}_only", f"H3K4me3 | {b}_only", "H3K27me3 | common", f"H3K27me3 | {a}_only",
            f"H3K27me3 | {b}_only", f"Switch | H3K4me3 in {a}, H3K27me3 in {b}", f"Switch | H3K27me3 in {a}, H3K4me3 in {b}",
            "Bivalent in both"] + [f"Bivalent in {a} only | {b}: {s}" for s in ("H3K4me3 only", "H3K27me3 only", "unmarked")] + \
           [f"Bivalent in {b} only | {a}: {s}" for s in ("H3K4me3 only", "H3K27me3 only", "unmarked")]

def write_df(ws, df, r0=1, fill=None):
    for j, c in enumerate(df.columns, 1):
        x = ws.cell(row=r0, column=j, value=str(c)); x.font = BOLD
        if fill is not None: x.fill = fill
        x.alignment = Alignment(wrap_text=True, vertical="top")
    for i, row in enumerate(df.itertuples(index=False), r0 + 1):
        for j, v in enumerate(row, 1):
            if pd.isna(v) or v == "": continue
            ws.cell(row=i, column=j, value=v.item() if hasattr(v, "item") else v).font = FONT
    for j, c in enumerate(df.columns, 1):
        w = max([len(str(c)) // 2 + 2] + [len(str(x)) + 2 for x in df.iloc[:300, j - 1]]) if len(df) else len(str(c))
        ws.column_dimensions[get_column_letter(j)].width = min(max(w, 12), 60)
    ws.freeze_panes = ws.cell(row=r0 + 1, column=1)

def list_sheet(ws, comp, a, b, sheet):
    cols = [c for c in order(a, b) if (sheet == "bivalent") == c.startswith("Bivalent")]
    sub = lists[(lists.comparison == comp) & (lists.sheet == sheet)]
    data = {f"{c}\n(n = {(sub.list == c).sum():,})": sorted(sub.label[sub.list == c]) for c in cols}
    n = max(len(v) for v in data.values())
    df = pd.DataFrame({k: v + [""] * (n - len(v)) for k, v in data.items()})
    write_df(ws, df, fill=FILL[sheet]); ws.row_dimensions[1].height = 45

wb = Workbook(); ws = wb.active; ws.title = "README"
readme = [
    ("Differential peak comparison (version 2): ncPericyte vs mesPericyte, Mesoderm vs mesPericyte", TITLE), ("", FONT),
    ("What changed from version 1", BOLD),
    ("1. Every gene now appears in exactly one column. Genes that are bivalent (H3K4me3 + H3K27me3) in either cell type are moved to their own sheets (Bivalent_*), split by whether they are bivalent in one cell type, the other, or both, and by the state in the other cell type.", FONT),
    ("2. The Genes_* sheets list only genes that are not bivalent in either cell type. Genes with H3K4me3 in one cell type and H3K27me3 in the other (which previously appeared in two columns) are in two 'Switch' columns.", FONT),
    ("3. Promoters are now TSS +/- 2.5 kb of each gene's MANE Select transcript (NCBI MANE v1.5), the same as in the RNA-seq integration workbooks. Version 1 used the GTF gene start, which for 2,560 genes is more than 2.5 kb away from the main TSS. Gene counts therefore differ slightly from version 1.", FONT),
    ("4. Enrichment was re-run for the new lists (same method). The bivalent columns replace the earlier State_transitions enrichment.", FONT),
    ("", FONT), ("How to read the gene sheets (A = ncPericyte or Mesoderm, B = mesPericyte)", BOLD),
    ("H3K4me3 | common: H3K4me3 only in both.  H3K4me3 | A_only: H3K4me3 only in A, no mark in B (and B_only the reverse).", FONT),
    ("H3K27me3 | common / A_only / B_only: the same for H3K27me3.", FONT),
    ("Switch | H3K4me3 in A, H3K27me3 in B: active-marked in A, repressed-marked in B (and the reverse column).", FONT),
    ("Bivalent in both: bivalent in A and B.  Bivalent in A only | B: H3K4me3 only = bivalent in A, resolved to H3K4me3 only in B; likewise H3K27me3 only / unmarked; and Bivalent in B only | A: ... the reverse.", FONT),
    ("Genes with no mark in either cell type are not listed. Column headers give the number of genes. The few gene names shared by two Ensembl genes are shown as NAME (Ensembl ID).", FONT),
    ("", FONT), ("Methods", BOLD),
    ("H3K4me3: MACS2 narrow peaks (vs matched IgG). H3K27me3: MACS2 broad peaks merged into domains (peaks within 5 kb joined). A gene carries a mark in a cell type if a peak/domain overlaps its promoter.", FONT),
    ("Enrichment: one-sided hypergeometric test, MSigDB 7.5.1 (Hallmark, GO Biological Process, Reactome, KEGG), gene sets of 15-500 genes, >= 3 genes overlapping, Benjamini-Hochberg FDR within each list and collection; padj < 0.05 shown. Background: 'common' and 'Bivalent in both' lists vs all protein-coding genes; all other lists vs genes with any mark in either cell type.", FONT),
    ("", FONT), ("Important caveats (unchanged)", BOLD),
    ("1. One sample per cell type, no replicates: these are presence/absence comparisons, not statistical differential binding. Treat unique sets as candidates.", FONT),
    ("2. All comparisons cross processing runs; H3K27me3 signal-to-noise differed between runs, so H3K27me3 unique counts are partly technical.", FONT),
    ("3. Presence/absence depends on the peak-calling threshold. Signal-based changes for every promoter are in 2_Chromatin_expression_integration.xlsx (Promoter signal) of the RNA-seq results.", FONT),
    ("4. Merged H3K27me3 regions can chain broad domains together; region counts for H3K27me3 are less meaningful than base pairs shared (Mb shared, Jaccard) and gene-level results.", FONT),
    ("", FONT), ("Sheets", BOLD),
    ("Summary: region-level comparison (unchanged from version 1). Gene_list_counts: number of genes in every column of the gene sheets.", FONT),
    ("Genes_ncPC_vs_mesPC / Bivalent_ncPC_vs_mesPC, Genes_Meso_vs_mesPC / Bivalent_Meso_vs_mesPC: gene lists (each gene in one column of one of the two sheets).", FONT),
    ("Enrichment: significant gene-set results for every list.  Promoter_states: state of every protein-coding promoter (MANE) per cell type.  State_transitions: gene counts between states.", FONT),
    ("Region-level tables (with nearest gene) and BED files are in the regions/ folder next to this workbook (unchanged).", FONT),
]
for i, (t, f) in enumerate(readme, 1):
    c = ws.cell(row=i, column=1, value=t); c.font = f; c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 140

old = load_workbook(old_xlsx, read_only=True)["Summary"]
rows = list(old.iter_rows(values_only=True))
summ = pd.DataFrame(rows[1:], columns=rows[0]).dropna(how="all")
summ = summ[[c for c in summ.columns if c and not str(c).startswith("Genes ")]]
write_df(wb.create_sheet("Summary"), summ)

gc = counts.copy(); gc["comparison"] = gc.comparison.map({"ncPC_vs_mesPC": "ncPericyte vs mesPericyte", "Meso_vs_mesPC": "Mesoderm vs mesPericyte"})
gc["sheet"] = gc.sheet.map({"marked": "Genes_*", "bivalent": "Bivalent_*"})
ordmap = {}
for comp, a, b in COMPS:
    for i, c in enumerate(order(a, b)): ordmap[(comp, c)] = i
counts["o"] = [ordmap[(c, l)] for c, l in zip(counts.comparison, counts.list)]
gc = gc.loc[counts.sort_values(["comparison", "o"], ascending=[False, True]).index].rename(columns={"N": "genes"})
write_df(wb.create_sheet("Gene_list_counts"), gc)

for comp, a, b in COMPS:
    list_sheet(wb.create_sheet(f"Genes_{comp}"), comp, a, b, "marked")
    list_sheet(wb.create_sheet(f"Bivalent_{comp}"), comp, a, b, "bivalent")

e = enr[enr.padj_BH < 0.05].copy()
e["comparison"] = e.comparison.map({"ncPC_vs_mesPC": "ncPericyte vs mesPericyte", "Meso_vs_mesPC": "Mesoderm vs mesPericyte"})
write_df(wb.create_sheet("Enrichment"), e)
write_df(wb.create_sheet("Promoter_states"), states)
write_df(wb.create_sheet("State_transitions"), trans)
wb.save(out)
print("written", out, "| genes per comparison:", lists.groupby("comparison").size().to_dict())
