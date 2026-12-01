#!/usr/bin/env Rscript
# =============================================================================
# 05_bivalent_resolution.R  -  what happens to Mesoderm bivalent promoters in each pericyte type?
#
# Start set: protein-coding genes whose MANE promoter (TSS +/- 2.5 kb) is bivalent in Mesoderm
#   (H3K4me3 peak AND H3K27me3 domain), from 02_promoter_state_vs_expression.R (MANE).
# Fate in mesPericyte and in ncPericyte: Active (H3K4me3 only), Repressed (H3K27me3 only),
#   Bivalent (kept), Unmarked (both lost).
# Note: mesPericytes derive from Mesoderm; ncPericytes derive from Neural Crest, so for ncPericyte
#   Mesoderm is a reference state, not its direct precursor (NeuralCrest -> ncPericyte is added once
#   the new NeuralCrest CUT&RUN data are in).
# Expression: edgeR QL on the 12 WT samples (same model as 03_de_edger.R), contrasts
#   mesPC vs Mesoderm and ncPC vs Mesoderm (FDR < 0.05, |log2FC| >= 1 = up/down).
# Fate groups of special interest:
#   divergent  : Active in one pericyte type and Repressed in the other
#   shared     : same fate in both
# Enrichment: ORA (fgsea::fora, MSigDB 7.5.1 Hallmark / GO BP / Reactome) of each fate group,
#   universe = all Mesoderm-bivalent genes with RNA data (so it asks what is special within the
#   bivalent set, not bivalent vs the genome).
#
# Usage: Rscript 05_bivalent_resolution.R <expression_matrix.tsv> <Sample_info.csv> <promoter_state_per_gene.tsv> <outdir>
#        (promoter_state_per_gene.tsv = Promoter_state_vs_expression_MANE/promoter_state_expression_per_gene.tsv)
# =============================================================================
suppressPackageStartupMessages({ library(edgeR); library(ggplot2); library(pheatmap); library(fgsea); library(msigdbr); library(data.table) })
set.seed(42)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 05_bivalent_resolution.R <expression_matrix.tsv> <Sample_info.csv> <promoter_state_per_gene.tsv> <outdir>")
matrix_file <- args[1]; info_file <- args[2]; state_file <- args[3]; outdir <- args[4]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
FATE <- c("H3K4me3 only" = "Active", "H3K27me3 only" = "Repressed", "Bivalent" = "Bivalent", "Unmarked" = "Unmarked")
FATE_LEVELS <- c("Active", "Bivalent", "Repressed", "Unmarked")
FATE_COLS <- c(Active = "#1b7837", Bivalent = "#9970ab", Repressed = "#b2182b", Unmarked = "#bdbdbd")

# ---- RNA: edgeR, pericytes vs Mesoderm --------------------------------------------------------------
m <- read.delim(matrix_file, check.names = FALSE, stringsAsFactors = FALSE); m <- m[!grepl("^ERCC-", m$gene_id), ]
info <- read.csv(info_file, stringsAsFactors = FALSE); info$lib <- sub("^(ZSJJND_[0-9]+)_.*$", "\\1", info$filename)
info <- info[info$genotype == "WTC11" & info$cell_type %in% c("Mesoderm", "mesPC", "ncPC"), ]
grp <- factor(info$cell_type, levels = c("Mesoderm", "mesPC", "ncPC"))
y <- DGEList(as.matrix(m[, paste0(info$lib, "_count")]), group = grp); rownames(y) <- m$gene_id
y <- normLibSizes(y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE])
design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
y <- estimateDisp(y, design, robust = TRUE); fit <- glmQLFit(y, design, robust = TRUE)
de <- lapply(c(mesPC = "mesPC", ncPC = "ncPC"), function(p) {
  con <- setNames(c(-1, 0, 0), levels(grp)); con[p] <- 1
  t <- topTags(glmQLFTest(fit, contrast = con), n = Inf, sort.by = "none")$table
  data.frame(gene_id = rownames(t), log2FC = round(t$logFC, 3), FDR = signif(t$FDR, 4),
             DE = ifelse(t$FDR < 0.05 & t$logFC >= 1, "up", ifelse(t$FDR < 0.05 & t$logFC <= -1, "down", "ns"))) })

# ---- bivalent set and fates -----------------------------------------------------------------------------
st <- read.delim(state_file)
b <- st[st$state_Mesoderm == "Bivalent", ]
b$fate_mesPericyte <- factor(FATE[b$state_mesPericyte], levels = FATE_LEVELS)
b$fate_ncPericyte  <- factor(FATE[b$state_ncPericyte],  levels = FATE_LEVELS)
b$fate_pair <- paste0("mesPC ", b$fate_mesPericyte, " / ncPC ", b$fate_ncPericyte)
b$group <- ifelse(b$fate_mesPericyte == "Active" & b$fate_ncPericyte == "Repressed", "Active in mesPC, Repressed in ncPC",
           ifelse(b$fate_mesPericyte == "Repressed" & b$fate_ncPericyte == "Active", "Repressed in mesPC, Active in ncPC",
           ifelse(b$fate_mesPericyte == b$fate_ncPericyte, paste(b$fate_mesPericyte, "in both"), "Other combination")))
for (p in c("mesPC", "ncPC")) { d <- de[[p]][match(b$gene_id, de[[p]]$gene_id), ]
  b[[paste0("RNA_log2FC_", p, "_vs_Mesoderm")]] <- d$log2FC; b[[paste0("RNA_FDR_", p, "_vs_Mesoderm")]] <- d$FDR
  b[[paste0("RNA_", p, "_vs_Mesoderm")]] <- ifelse(is.na(d$DE), "not tested (low)", d$DE) }
out <- b[, c("gene", "gene_id", "group", "fate_mesPericyte", "fate_ncPericyte", "CPM_Mesoderm", "CPM_mesPericyte", "CPM_ncPericyte",
             grep("^RNA_", names(b), value = TRUE),
             grep("log2_over_IgG", names(b), value = TRUE))]
out <- out[order(out$group, -pmax(abs(ifelse(is.na(out$RNA_log2FC_mesPC_vs_Mesoderm), 0, out$RNA_log2FC_mesPC_vs_Mesoderm)),
                                  abs(ifelse(is.na(out$RNA_log2FC_ncPC_vs_Mesoderm), 0, out$RNA_log2FC_ncPC_vs_Mesoderm)))), ]
fwrite(out, file.path(outdir, "Mesoderm_bivalent_genes_fates.tsv"), sep = "\t", na = "")
cat(sprintf("Mesoderm bivalent protein-coding promoters: %d\n", nrow(b)))

# fate tables
fm <- as.data.frame.matrix(table(mesPericyte = b$fate_mesPericyte, ncPericyte = b$fate_ncPericyte))
fwrite(cbind(mesPericyte_fate = rownames(fm), fm), file.path(outdir, "fate_matrix_mesPC_x_ncPC.tsv"), sep = "\t")
print(fm)
sumtab <- rbindlist(lapply(c(mesPericyte = "mesPC", ncPericyte = "ncPC"), function(p) {
  f <- b[[paste0("fate_", ifelse(p == "mesPC", "mesPericyte", "ncPericyte"))]]; r <- b[[paste0("RNA_", p, "_vs_Mesoderm")]]
  data.table(pericyte = p, fate = FATE_LEVELS, n_genes = as.integer(table(f)[FATE_LEVELS]),
             pct = round(100 * as.integer(table(f)[FATE_LEVELS]) / length(f), 1),
             RNA_up_vs_Mesoderm = sapply(FATE_LEVELS, function(x) sum(f == x & r == "up")),
             RNA_down_vs_Mesoderm = sapply(FATE_LEVELS, function(x) sum(f == x & r == "down")),
             median_log2FC_vs_Mesoderm = sapply(FATE_LEVELS, function(x) round(median(b[[paste0("RNA_log2FC_", p, "_vs_Mesoderm")]][f == x], na.rm = TRUE), 2))) }))
fwrite(sumtab, file.path(outdir, "fate_summary.tsv"), sep = "\t"); print(sumtab)
gtab <- as.data.frame(table(group = b$group)); fwrite(gtab[order(-gtab$Freq), ], file.path(outdir, "fate_groups.tsv"), sep = "\t")

# ---- figures ---------------------------------------------------------------------------------------------------
g1 <- ggplot(sumtab, aes(pericyte, n_genes, fill = factor(fate, levels = rev(FATE_LEVELS)))) + geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%s\n%d (%.0f%%)", fate, n_genes, pct)), position = position_stack(vjust = 0.5), size = 2.8) +
  scale_fill_manual(values = FATE_COLS, guide = "none") + theme_bw(base_size = 10) +
  labs(x = NULL, y = "Mesoderm bivalent promoters", title = sprintf("Fate of the %s Mesoderm bivalent promoters", format(nrow(b), big.mark = ",")),
       subtitle = "promoter state in each pericyte type (MANE TSS +/- 2.5 kb)")
ggsave(file.path(outdir, "Fig1_bivalent_fates.png"), g1, width = 5, height = 5.5, dpi = 200)

png(file.path(outdir, "Fig2_fate_matrix.png"), width = 1300, height = 1050, res = 200)
pheatmap(as.matrix(fm), cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = TRUE, number_format = "%d", fontsize_number = 9,
         color = colorRampPalette(c("white", "#6a51a3"))(50), main = "Mesoderm bivalent promoters:\nfate in mesPericyte (rows) x ncPericyte (columns)", fontsize = 9)
dev.off()

lg <- rbind(data.frame(pericyte = "mesPericyte", fate = b$fate_mesPericyte, log2FC = b$RNA_log2FC_mesPC_vs_Mesoderm),
            data.frame(pericyte = "ncPericyte", fate = b$fate_ncPericyte, log2FC = b$RNA_log2FC_ncPC_vs_Mesoderm))
lg <- lg[!is.na(lg$log2FC), ]
g3 <- ggplot(lg, aes(fate, log2FC, fill = fate)) + geom_hline(yintercept = 0, colour = "grey50") +
  geom_violin(scale = "width", colour = NA, alpha = 0.8) + geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  facet_wrap(~pericyte) + scale_fill_manual(values = FATE_COLS, guide = "none") + coord_cartesian(ylim = c(-8, 8)) + theme_bw(base_size = 10) +
  labs(x = "promoter fate in the pericyte type", y = "RNA log2 FC vs Mesoderm", title = "Expression change of Mesoderm bivalent genes by promoter fate",
       subtitle = "genes passing edgeR filterByExpr")
ggsave(file.path(outdir, "Fig3_fate_vs_expression_change.png"), g3, width = 8, height = 4.8, dpi = 200)

# divergent genes heatmap (expression), top by |difference between pericytes|
dv <- b[b$group %in% c("Active in mesPC, Repressed in ncPC", "Repressed in mesPC, Active in ncPC"), ]
dv <- dv[order(-abs(log2(dv$CPM_mesPericyte + 1) - log2(dv$CPM_ncPericyte + 1))), ]
dv <- dv[order(dv$group), ]; dv <- do.call(rbind, lapply(split(dv, dv$group), function(d) head(d, 30)))
if (nrow(dv)) {
  hm <- log2(as.matrix(dv[, c("CPM_Mesoderm", "CPM_mesPericyte", "CPM_ncPericyte")]) + 1); rownames(hm) <- make.unique(dv$gene)
  colnames(hm) <- c("Mesoderm", "mesPericyte", "ncPericyte")
  png(file.path(outdir, "Fig4_divergent_genes.png"), width = 1200, height = 2600, res = 200)
  pheatmap(hm, cluster_cols = FALSE, cluster_rows = FALSE, annotation_row = data.frame(group = dv$group, row.names = rownames(hm)),
           gaps_row = cumsum(table(dv$group)), color = colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(50), fontsize_row = 6, fontsize = 7,
           main = "Mesoderm-bivalent genes resolved in opposite\ndirections in the two pericyte types (log2 CPM + 1; top 30 each)")
  dev.off()
}

# ---- enrichment per fate group (universe = bivalent genes with RNA data) ------------------------------------------
gs <- lapply(list(Hallmark = c("H", NA), GO_BP = c("C5", "GO:BP"), Reactome = c("C2", "CP:REACTOME")), function(d) {
  x <- if (is.na(d[2])) msigdbr(species = "Homo sapiens", category = d[1]) else msigdbr(species = "Homo sapiens", category = d[1], subcategory = d[2])
  split(x$ensembl_gene, x$gs_name) })
universe <- b$gene_id
sets <- c(split(b$gene_id, b$group),
          setNames(lapply(FATE_LEVELS, function(f) b$gene_id[b$fate_mesPericyte == f]), paste("mesPC fate:", FATE_LEVELS)),
          setNames(lapply(FATE_LEVELS, function(f) b$gene_id[b$fate_ncPericyte == f]), paste("ncPC fate:", FATE_LEVELS)))
ora <- rbindlist(lapply(names(gs), function(coll) {
  gsl <- lapply(gs[[coll]], function(s) intersect(unique(s), universe)); gsl <- gsl[lengths(gsl) >= 10 & lengths(gsl) <= 500]
  rbindlist(lapply(sets, function(h) { if (length(h) < 10 || length(h) == length(universe)) return(NULL)
    r <- fora(gsl, h, universe, minSize = 10, maxSize = 500); r$collection <- coll; r }), idcol = "gene_group") }), fill = TRUE)
ora$overlapGenes <- sapply(ora$overlapGenes, function(o) paste(head(b$gene[match(o, b$gene_id)], 30), collapse = ","))
ora <- ora[order(ora$gene_group, ora$padj)]
fwrite(ora, file.path(outdir, "enrichment_fate_groups.tsv"), sep = "\t")
cat("Enriched sets (FDR < 0.05) per group:\n"); print(ora[padj < 0.05, .N, by = gene_group])
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done. Outputs in", outdir, "\n")
