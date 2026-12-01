#!/usr/bin/env Rscript
# =============================================================================
# 03_de_edger.R  -  differential expression (edgeR quasi-likelihood) + enrichment
#
# Samples : WT Mesoderm, mesPC, ncPC (4 replicates each, all kept; see 01_qc.R).
#           NeuralCrest / KO / primary cells are not in the model for now
#           (add groups to GROUPS and contrasts to CONTRASTS to extend).
# Model   : ~ 0 + group, filterByExpr -> TMM -> estimateDisp -> glmQLFit(robust = TRUE)
#           -> glmQLFTest per contrast. Fractional counts used as they are.
# Calls   : DE = FDR < 0.05 and |log2FC| >= 1 (both reported; full tables keep all genes).
# Robustness (ncPC contrasts): the 4 ncPC replicates are heterogeneous (QC), so the
#           ncPC contrast is re-run leaving out each ncPC replicate in turn; each DE gene
#           gets 'loo_support' = in how many of the 4 leave-one-out fits it is still DE.
# Enrichment: MSigDB 7.5.1 (msigdbr, Ensembl IDs) - Hallmark, GO BP, Reactome.
#   - GSEA (fgsea) on all tested genes ranked by sign(log2FC) * -log10(P)
#   - over-representation (fgsea::fora) of up and down DE genes, universe = tested genes
#
# Usage: Rscript 03_de_edger.R <expression_matrix.tsv> <Sample_info.csv> <outdir>
# =============================================================================
suppressPackageStartupMessages({
  library(edgeR); library(ggplot2); library(ggrepel); library(pheatmap)
  library(fgsea); library(msigdbr); library(data.table)
})
set.seed(42)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 03_de_edger.R <expression_matrix.tsv> <Sample_info.csv> <outdir>")
matrix_file <- args[1]; info_file <- args[2]; outdir <- args[3]
dir.create(file.path(outdir, "enrichment"), recursive = TRUE, showWarnings = FALSE)

GROUPS    <- c("Mesoderm", "mesPC", "ncPC")                     # Sample_info cell_type values (WTC11)
CONTRASTS <- list(ncPC_vs_mesPC = c("ncPC", "mesPC"),            # log2FC > 0 = higher in the first group
                  Mesoderm_vs_mesPC = c("Mesoderm", "mesPC"))
FDR_CUT <- 0.05; LFC_CUT <- 1
GROUP_COLS <- c(Mesoderm = "#1b9e77", mesPC = "#7570b3", ncPC = "#e7298a")

# ---- data ----------------------------------------------------------------------------
m <- read.delim(matrix_file, check.names = FALSE, stringsAsFactors = FALSE)
m <- m[!grepl("^ERCC-", m$gene_id), ]
info <- read.csv(info_file, stringsAsFactors = FALSE)
info$lib <- sub("^(ZSJJND_[0-9]+)_.*$", "\\1", info$filename)
info <- info[info$genotype == "WTC11" & info$cell_type %in% GROUPS, ]
info$group <- factor(info$cell_type, levels = GROUPS)
info <- info[order(info$group, info$replicate), ]
info$label <- paste(info$group, info$replicate, sep = "_")
counts <- as.matrix(m[, paste0(info$lib, "_count")]); rownames(counts) <- m$gene_id; colnames(counts) <- info$label
genes <- data.frame(gene_id = m$gene_id,
                    gene_name = ifelse(is.na(m$gene_name) | m$gene_name == "", m$gene_id, m$gene_name),
                    gene_biotype = m$gene_biotype, row.names = m$gene_id)

fit_model <- function(samples) {
  grp <- droplevels(info$group[match(samples, info$label)])
  y <- DGEList(counts[, samples], group = grp, genes = genes)
  keep <- filterByExpr(y, group = grp)
  y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
  design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  y <- estimateDisp(y, design, robust = TRUE)
  list(y = y, design = design, fit = glmQLFit(y, design, robust = TRUE))
}
test <- function(f, pair) {
  con <- setNames(numeric(ncol(f$design)), colnames(f$design)); con[pair[1]] <- 1; con[pair[2]] <- -1
  tt <- topTags(glmQLFTest(f$fit, contrast = con), n = Inf, sort.by = "none")$table
  tt$DE <- ifelse(tt$FDR < FDR_CUT & tt$logFC >= LFC_CUT, "up", ifelse(tt$FDR < FDR_CUT & tt$logFC <= -LFC_CUT, "down", "ns"))
  tt
}

main <- fit_model(info$label)
y <- main$y
cat(sprintf("Samples: %d; genes tested after filterByExpr: %d\n", ncol(y), nrow(y)))
cat(sprintf("Common BCV: %.3f; prior df (QL): %.1f\n", sqrt(y$common.dispersion), median(main$fit$df.prior)))
png(file.path(outdir, "BCV_and_QL_dispersion.png"), width = 2000, height = 900, res = 200)
par(mfrow = c(1, 2)); plotBCV(y, main = "Biological coefficient of variation"); plotQLDisp(main$fit, main = "QL dispersion"); dev.off()

lcpm <- cpm(y, log = TRUE, prior.count = 2)
grp_mean_cpm <- sapply(GROUPS, function(g) rowMeans(cpm(y)[, info$label[info$group == g], drop = FALSE]))
colnames(grp_mean_cpm) <- paste0("meanCPM_", GROUPS)
write.table(data.frame(gene_id = rownames(lcpm), gene_name = y$genes$gene_name, round(lcpm, 4), check.names = FALSE),
            file.path(outdir, "logCPM_TMM_WT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- gene sets (Ensembl IDs) ---------------------------------------------------------------
gs_def <- list(Hallmark = c("H", NA), GO_BP = c("C5", "GO:BP"), Reactome = c("C2", "CP:REACTOME"))
gene_sets <- lapply(gs_def, function(d) {
  x <- if (is.na(d[2])) msigdbr(species = "Homo sapiens", category = d[1]) else msigdbr(species = "Homo sapiens", category = d[1], subcategory = d[2])
  split(x$ensembl_gene, x$gs_name)
})

# ---- per contrast ----------------------------------------------------------------------------
summary_rows <- list(); top_for_heatmap <- character(0)
hox_like <- function(n) grepl("^HOX[ABCD][0-9]+$", n)
for (cn in names(CONTRASTS)) {
  pair <- CONTRASTS[[cn]]
  tt <- test(main, pair)

  # leave-one-out robustness for contrasts involving ncPC
  if ("ncPC" %in% pair) {
    loo <- sapply(info$label[info$group == "ncPC"], function(drop) {
      f <- fit_model(setdiff(info$label, drop)); t2 <- test(f, pair)
      d <- setNames(t2$DE, rownames(t2))[rownames(tt)]; !is.na(d) & d == tt$DE & tt$DE != "ns" })
    tt$loo_support <- ifelse(tt$DE == "ns", NA, rowSums(loo))
    colnames(loo) <- paste0("DE_without_", colnames(loo))
  } else tt$loo_support <- NA

  out <- data.frame(tt[, c("gene_id", "gene_name", "gene_biotype")], log2FC = round(tt$logFC, 4), logCPM = round(tt$logCPM, 3),
                    F = round(tt$F, 3), PValue = signif(tt$PValue, 4), FDR = signif(tt$FDR, 4), DE = tt$DE,
                    loo_support = tt$loo_support, round(grp_mean_cpm[rownames(tt), paste0("meanCPM_", pair)], 3),
                    round(cpm(y)[rownames(tt), info$label[info$group %in% pair]], 3), check.names = FALSE)
  out <- out[order(out$PValue), ]
  write.table(out, file.path(outdir, paste0("DE_", cn, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  write.table(out[out$DE != "ns", ], file.path(outdir, paste0("DE_", cn, "_significant.tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

  n_up <- sum(out$DE == "up"); n_dn <- sum(out$DE == "down")
  summary_rows[[cn]] <- data.frame(contrast = cn, up_in = pair[1], down_in = pair[2], genes_tested = nrow(out),
    FDR05_any_FC = sum(out$FDR < FDR_CUT), up = n_up, down = n_dn,
    up_protein_coding = sum(out$DE == "up" & out$gene_biotype == "protein_coding"),
    down_protein_coding = sum(out$DE == "down" & out$gene_biotype == "protein_coding"),
    DE_supported_4of4_LOO = if ("ncPC" %in% pair) sum(out$loo_support == 4, na.rm = TRUE) else NA,
    DE_supported_3plus_LOO = if ("ncPC" %in% pair) sum(out$loo_support >= 3, na.rm = TRUE) else NA)
  cat(sprintf("%s: %d up in %s, %d up in %s (FDR < %.2f, |log2FC| >= %g)\n", cn, n_up, pair[1], n_dn, pair[2], FDR_CUT, LFC_CUT))

  # volcano
  lab <- out[out$DE != "ns", ]
  lab <- rbind(head(lab[lab$log2FC > 0 & lab$gene_biotype == "protein_coding", ], 15), head(lab[lab$log2FC < 0 & lab$gene_biotype == "protein_coding", ], 15),
               out[hox_like(out$gene_name) & out$DE != "ns", ])
  lab <- lab[!duplicated(lab$gene_id), ]
  out$col <- factor(out$DE, levels = c("up", "down", "ns"))
  g <- ggplot(out, aes(log2FC, -log10(PValue), colour = col)) + geom_point(size = 0.6, alpha = 0.6) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = 2, colour = "grey50") +
    geom_text_repel(data = lab, aes(label = gene_name), size = 2.4, colour = "black", max.overlaps = 40, min.segment.length = 0) +
    scale_colour_manual(values = c(up = unname(GROUP_COLS[pair[1]]), down = unname(GROUP_COLS[pair[2]]), ns = "grey75"),
                        labels = c(up = sprintf("higher in %s (%d)", pair[1], n_up), down = sprintf("higher in %s (%d)", pair[2], n_dn), ns = "not significant"), name = NULL) +
    theme_bw(base_size = 10) + theme(legend.position = "top") +
    labs(x = sprintf("log2 fold change (%s / %s)", pair[1], pair[2]), y = "-log10 P",
         title = sprintf("%s vs %s (edgeR QL, 4 vs 4 WT replicates)", pair[1], pair[2]),
         subtitle = sprintf("FDR < %.2f and |log2FC| >= %g; labels = top protein-coding genes and DE HOX genes", FDR_CUT, LFC_CUT))
  ggsave(file.path(outdir, paste0("volcano_", cn, ".png")), g, width = 8, height = 7, dpi = 200)
  ggsave(file.path(outdir, paste0("volcano_", cn, ".pdf")), g, width = 8, height = 7)

  g <- ggplot(out, aes(logCPM, log2FC, colour = col)) + geom_point(size = 0.6, alpha = 0.6) + geom_hline(yintercept = 0) +
    scale_colour_manual(values = c(up = unname(GROUP_COLS[pair[1]]), down = unname(GROUP_COLS[pair[2]]), ns = "grey75"), guide = "none") +
    theme_bw(base_size = 10) + labs(x = "average log2 CPM", y = sprintf("log2 fold change (%s / %s)", pair[1], pair[2]), title = sprintf("MA plot: %s vs %s", pair[1], pair[2]))
  ggsave(file.path(outdir, paste0("MA_", cn, ".png")), g, width = 7, height = 5, dpi = 200)

  sig <- out[out$DE != "ns" & out$gene_biotype == "protein_coding", ]
  top_for_heatmap <- union(top_for_heatmap, c(head(sig$gene_id[sig$log2FC > 0], 25), head(sig$gene_id[sig$log2FC < 0], 25)))

  # ---- enrichment ----
  rnk <- setNames(sign(tt$logFC) * -log10(tt$PValue), tt$gene_id)
  rnk <- sort(rnk[is.finite(rnk)], decreasing = TRUE)
  universe <- tt$gene_id
  for (coll in names(gene_sets)) {
    gsl <- lapply(gene_sets[[coll]], function(s) intersect(unique(s), universe))
    gsl <- gsl[lengths(gsl) >= 15 & lengths(gsl) <= 500]
    gs <- fgseaMultilevel(gsl, rnk, minSize = 15, maxSize = 500, eps = 0, nproc = 1)
    gs <- gs[order(gs$padj, -abs(gs$NES)), ]
    gs$leadingEdge_genes <- sapply(gs$leadingEdge, function(le) paste(head(genes[le, "gene_name"], 25), collapse = ","))
    gs$leadingEdge <- NULL
    gs$direction <- ifelse(gs$NES > 0, paste("higher in", pair[1]), paste("higher in", pair[2]))
    fwrite(gs, file.path(outdir, "enrichment", sprintf("GSEA_%s_%s.tsv", cn, coll)), sep = "\t")
    ora <- rbindlist(lapply(c(up = "up", down = "down"), function(d) {
      hits <- tt$gene_id[tt$DE == d]; if (length(hits) < 5) return(NULL)
      r <- fora(gsl, hits, universe, minSize = 15, maxSize = 500)
      r$set <- if (d == "up") paste("higher in", pair[1]) else paste("higher in", pair[2])
      r$overlapGenes <- sapply(r$overlapGenes, function(o) paste(head(genes[o, "gene_name"], 30), collapse = ","))
      r }), fill = TRUE)
    if (nrow(ora)) fwrite(ora[order(ora$padj), ], file.path(outdir, "enrichment", sprintf("ORA_%s_%s.tsv", cn, coll)), sep = "\t")

    # dot plot: top GSEA sets per direction
    top <- rbind(head(gs[gs$padj < 0.05 & gs$NES > 0, ], 12), head(gs[gs$padj < 0.05 & gs$NES < 0, ], 12))
    if (nrow(top)) {
      top$name <- substr(gsub("_", " ", sub("^(HALLMARK|GOBP|REACTOME)_", "", top$pathway)), 1, 60)
      top$name <- factor(top$name, levels = unique(top$name[order(top$NES)]))
      g <- ggplot(top, aes(NES, name, size = size, colour = -log10(padj))) + geom_point() + geom_vline(xintercept = 0, colour = "grey60") +
        scale_colour_viridis_c(option = "C", end = 0.9) + theme_bw(base_size = 8) +
        labs(x = sprintf("NES  (< 0 higher in %s  |  > 0 higher in %s)", pair[2], pair[1]), y = NULL, size = "genes",
             title = sprintf("GSEA %s: %s vs %s", coll, pair[1], pair[2]), subtitle = "top 12 sets per direction, FDR < 0.05")
      ggsave(file.path(outdir, "enrichment", sprintf("GSEA_%s_%s.png", cn, coll)), g, width = 8.5, height = 0.25 * nrow(top) + 1.6, dpi = 200, limitsize = FALSE)
    }
    cat(sprintf("  GSEA %-8s: %d sets FDR < 0.05 (%d higher in %s, %d higher in %s)\n", coll, sum(gs$padj < 0.05, na.rm = TRUE),
                sum(gs$padj < 0.05 & gs$NES > 0, na.rm = TRUE), pair[1], sum(gs$padj < 0.05 & gs$NES < 0, na.rm = TRUE), pair[2]))
  }
}
summ <- do.call(rbind, summary_rows)
write.table(summ, file.path(outdir, "DE_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
print(summ, row.names = FALSE)

# ---- heatmap of top DE genes across the 3 cell types ------------------------------------------
hm <- lcpm[top_for_heatmap, ]; rownames(hm) <- make.unique(y$genes[top_for_heatmap, "gene_name"])
ann <- data.frame(group = info$group, row.names = info$label)
png(file.path(outdir, "heatmap_top_DE_genes.png"), width = 1600, height = 3400, res = 200)
pheatmap(hm, scale = "row", cluster_cols = FALSE, clustering_method = "ward.D2", annotation_col = ann,
         annotation_colors = list(group = GROUP_COLS), gaps_col = cumsum(table(info$group)), fontsize_row = 5, fontsize = 7,
         border_color = NA, main = "Top 25 up / 25 down protein-coding DE genes per contrast\n(row z-score of TMM log2 CPM)")
dev.off()

# ---- HOX genes: log2FC in both contrasts ---------------------------------------------------------
hox <- do.call(rbind, lapply(names(CONTRASTS), function(cn) {
  d <- read.delim(file.path(outdir, paste0("DE_", cn, ".tsv"))); d <- d[hox_like(d$gene_name), ]
  data.frame(contrast = cn, gene = d$gene_name, log2FC = d$log2FC, FDR = d$FDR, DE = d$DE) }))
if (nrow(hox)) {
  hox$cluster <- substr(hox$gene, 1, 4); hox$num <- as.integer(sub("^HOX[ABCD]", "", hox$gene))
  hox$gene <- factor(hox$gene, levels = unique(hox$gene[order(hox$cluster, hox$num)]))
  g <- ggplot(hox, aes(gene, log2FC, fill = DE)) + geom_col() + facet_grid(contrast ~ cluster, scales = "free_x", space = "free_x") +
    geom_hline(yintercept = 0) + scale_fill_manual(values = c(up = "#b2182b", down = "#2166ac", ns = "grey70")) +
    theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    labs(x = NULL, y = "log2 fold change (first group / mesPC)", title = "HOX genes: expression change vs mesPC",
         subtitle = sprintf("up/down = FDR < %.2f and |log2FC| >= %g; only HOX genes passing filterByExpr", FDR_CUT, LFC_CUT))
  ggsave(file.path(outdir, "HOX_log2FC.png"), g, width = 10, height = 5.5, dpi = 200)
  write.table(hox[, 1:5], file.path(outdir, "HOX_DE.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done. Outputs in", outdir, "\n")
