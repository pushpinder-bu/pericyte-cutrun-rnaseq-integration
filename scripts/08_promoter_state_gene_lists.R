#!/usr/bin/env Rscript
# =============================================================================
# 08_promoter_state_gene_lists.R - gene lists by promoter state for the CUT&RUN comparisons, with every gene in
# exactly ONE list (bivalent genes kept apart), plus gene-set enrichment of each list.
#
# Comparisons: ncPericyte vs mesPericyte, Mesoderm vs mesPericyte (A = first cell type, B = mesPericyte).
# Promoters: MANE Select TSS +/- 2.5 kb (00b_mane_promoters_cutrun.qsub); state per cell type from the peak
#   calls: H3K4me3 only / bivalent (both marks) / H3K27me3 only / unmarked.
#
# Lists (genes unmarked in both cell types are not listed):
#   not bivalent in either cell type ('marked' sheet):
#     H3K4me3 | common     H3K4me3 only in A and in B
#     H3K4me3 | A_only     H3K4me3 only in A, unmarked in B        (and B_only the reverse)
#     H3K27me3 | common / A_only / B_only    the same for H3K27me3
#     Switch | H3K4me3 in A, H3K27me3 in B  (and the reverse)
#   bivalent in at least one cell type ('bivalent' sheet):
#     Bivalent in both
#     Bivalent in A only | B: H3K4me3 only / H3K27me3 only / unmarked   (and Bivalent in B only | A: ...)
#
# Enrichment: one-sided hypergeometric test (as in the first version of this workbook), MSigDB 7.5.1 Hallmark,
#   GO BP, Reactome, KEGG via msigdbr (Ensembl IDs); sets of 15-500 genes in the universe, >= 3 overlapping
#   genes; BH FDR within each list x collection. Universe: 'common' and 'Bivalent in both' lists -> all
#   protein-coding genes with a MANE promoter; all other lists -> genes with any mark in A or B.
#
# Usage: Rscript 08_promoter_state_gene_lists.R <overlap_dir with *_genes_matrix_mane.tsv> <outdir>
# =============================================================================
suppressPackageStartupMessages({ library(msigdbr); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 08_promoter_state_gene_lists.R <overlap_dir> <outdir>")
ov <- args[1]; outdir <- args[2]; dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
COMPS <- list(ncPC_vs_mesPC = c("ncPericyte", "mesPericyte"), Meso_vs_mesPC = c("Mesoderm", "mesPericyte"))
CELLS <- c("Mesoderm", "mesPericyte", "ncPericyte")

k4 <- fread(file.path(ov, "H3K4me3_genes_matrix_mane.tsv")); k27 <- fread(file.path(ov, "H3K27me3_genes_matrix_mane.tsv"))
stopifnot(identical(k4$gene_id, k27$gene_id))
st <- data.table(gene_id = k4$gene_id, gene_name = k4$gene_name)
for (c in CELLS) st[[c]] <- ifelse(k4[[c]] == 1 & k27[[c]] == 1, "bivalent", ifelse(k4[[c]] == 1, "H3K4me3_only",
                           ifelse(k27[[c]] == 1, "H3K27me3_only", "unmarked")))
fwrite(st, file.path(outdir, "promoter_states_MANE.tsv"), sep = "\t")

label_of <- function(sa, sb, a, b) {
  short <- c(H3K4me3_only = "H3K4me3 only", H3K27me3_only = "H3K27me3 only", unmarked = "unmarked")
  ifelse(sa == "bivalent" & sb == "bivalent", "Bivalent in both",
  ifelse(sa == "bivalent", paste0("Bivalent in ", a, " only | ", b, ": ", short[sb]),
  ifelse(sb == "bivalent", paste0("Bivalent in ", b, " only | ", a, ": ", short[sa]),
  ifelse(sa == "H3K4me3_only" & sb == "H3K4me3_only", "H3K4me3 | common",
  ifelse(sa == "H3K4me3_only" & sb == "unmarked", paste0("H3K4me3 | ", a, "_only"),
  ifelse(sa == "unmarked" & sb == "H3K4me3_only", paste0("H3K4me3 | ", b, "_only"),
  ifelse(sa == "H3K27me3_only" & sb == "H3K27me3_only", "H3K27me3 | common",
  ifelse(sa == "H3K27me3_only" & sb == "unmarked", paste0("H3K27me3 | ", a, "_only"),
  ifelse(sa == "unmarked" & sb == "H3K27me3_only", paste0("H3K27me3 | ", b, "_only"),
  ifelse(sa == "H3K4me3_only" & sb == "H3K27me3_only", paste0("Switch | H3K4me3 in ", a, ", H3K27me3 in ", b),
  ifelse(sa == "H3K27me3_only" & sb == "H3K4me3_only", paste0("Switch | H3K27me3 in ", a, ", H3K4me3 in ", b),
         NA_character_)))))))))))
}
col_order <- function(a, b) c("H3K4me3 | common", paste0("H3K4me3 | ", a, "_only"), paste0("H3K4me3 | ", b, "_only"),
  "H3K27me3 | common", paste0("H3K27me3 | ", a, "_only"), paste0("H3K27me3 | ", b, "_only"),
  paste0("Switch | H3K4me3 in ", a, ", H3K27me3 in ", b), paste0("Switch | H3K27me3 in ", a, ", H3K4me3 in ", b),
  "Bivalent in both", paste0("Bivalent in ", a, " only | ", b, ": ", c("H3K4me3 only", "H3K27me3 only", "unmarked")),
  paste0("Bivalent in ", b, " only | ", a, ": ", c("H3K4me3 only", "H3K27me3 only", "unmarked")))

lists <- rbindlist(lapply(names(COMPS), function(cn) { a <- COMPS[[cn]][1]; b <- COMPS[[cn]][2]
  d <- st[, .(gene_id, gene_name, state_A = get(a), state_B = get(b))]
  d[, list := label_of(state_A, state_B, a, b)]
  d <- d[!is.na(list)]
  d[, sheet := ifelse(grepl("^Bivalent", list), "bivalent", "marked")]
  d[, list := factor(list, levels = col_order(a, b))]
  d[, comparison := cn]; d[, A := a]; d[, B := b]
  d[order(list, gene_name)] }))
stopifnot(!anyDuplicated(lists[, .(comparison, gene_id)]))          # every gene in exactly one list
fwrite(lists[, .(comparison, A, B, sheet, list, gene_id, gene_name, state_A, state_B)], file.path(outdir, "gene_state_lists.tsv"), sep = "\t")
counts <- lists[, .N, by = .(comparison, sheet, list)][order(comparison, list)]
fwrite(counts, file.path(outdir, "gene_state_list_counts.tsv"), sep = "\t"); print(counts)

trans <- rbindlist(lapply(names(COMPS), function(cn) { a <- COMPS[[cn]][1]; b <- COMPS[[cn]][2]
  t <- as.data.frame.matrix(table(factor(st[[a]], levels = c("H3K4me3_only", "bivalent", "H3K27me3_only", "unmarked")),
                                  factor(st[[b]], levels = c("H3K4me3_only", "bivalent", "H3K27me3_only", "unmarked"))))
  data.table(comparison = cn, A_state = paste0(a, ": ", rownames(t)), setnames(as.data.table(t), paste0(b, ": ", colnames(t)))) }), fill = TRUE)
fwrite(trans, file.path(outdir, "state_transitions_MANE.tsv"), sep = "\t")

# ---- enrichment ----
gs_def <- list(Hallmark = c("H", NA), GO_BP = c("C5", "GO:BP"), Reactome = c("C2", "CP:REACTOME"), KEGG = c("C2", "CP:KEGG"))
GS <- lapply(gs_def, function(d) { x <- if (is.na(d[2])) msigdbr(species = "Homo sapiens", category = d[1]) else
  msigdbr(species = "Homo sapiens", category = d[1], subcategory = d[2]); x <- unique(x[, c("gs_name", "ensembl_gene")]); split(x$ensembl_gene, x$gs_name) })
all_msig <- unique(unlist(GS)); id2name <- setNames(st$gene_name, st$gene_id)
enr <- rbindlist(lapply(split(lists, by = c("comparison", "list"), drop = TRUE), function(d) {
  a <- d$A[1]; b <- d$B[1]; lst <- as.character(d$list[1])
  marked_either <- st$gene_id[st[[a]] != "unmarked" | st[[b]] != "unmarked"]
  both_list <- lst %in% c("H3K4me3 | common", "H3K27me3 | common", "Bivalent in both")
  U <- intersect(if (both_list) st$gene_id else marked_either, all_msig)
  g <- intersect(d$gene_id, U); if (length(g) < 5) return(NULL)
  rbindlist(lapply(names(GS), function(coll) {
    rows <- rbindlist(lapply(names(GS[[coll]]), function(s) { m <- intersect(GS[[coll]][[s]], U); K <- length(m)
      if (K < 15 || K > 500) return(NULL); ovl <- intersect(g, m); k <- length(ovl); if (k < 3) return(NULL)
      data.table(term = s, overlap = k, set_size = K, list_size = length(g), universe = length(U),
                 fold_enrichment = round(k / length(g) / (K / length(U)), 3), pvalue = phyper(k - 1, K, length(U) - K, length(g), lower.tail = FALSE),
                 genes = paste(sort(id2name[ovl]), collapse = ",")) }))
    if (!nrow(rows)) return(NULL)
    rows[, padj_BH := p.adjust(pvalue, "BH")]; rows[, collection := coll]; rows }))[
    , `:=`(comparison = d$comparison[1], list = lst, background = if (both_list) "all protein-coding genes" else paste("genes with any mark in", a, "or", b))] }), fill = TRUE)
enr <- enr[order(comparison, list, collection, padj_BH)]
setcolorder(enr, c("comparison", "list", "background", "collection", "term", "overlap", "set_size", "list_size", "universe", "fold_enrichment", "pvalue", "padj_BH", "genes"))
fwrite(enr, file.path(outdir, "enrichment_gene_state_lists.tsv"), sep = "\t")
cat("Enriched (padj < 0.05) per list:\n"); print(enr[padj_BH < 0.05, .N, by = .(comparison, list)])
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
