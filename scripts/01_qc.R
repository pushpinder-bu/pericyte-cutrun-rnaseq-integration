#!/usr/bin/env Rscript
# =============================================================================
# 01_qc.R  -  RNA-seq QC for the ZSJJND dataset (Sandeep, CReM)
#
# Input : ZSJJND-expression-matrix.tsv (featureCounts, fractional multi-mapper
#         counts, UMI-deduplicated; one *_count and one *_cpm column per sample)
#         Sample_info.csv (sample_id, filename, genotype, cell_type, replicate, group)
# Output: <outdir>/  tables (.tsv) + figures (.png/.pdf)
#
# What it does
#   1. Reads raw counts, drops ERCC spike-ins, links columns to Sample_info.
#   2. Per-sample metrics: library size, detected genes, biotype and MT shares.
#   3. edgeR: filterByExpr -> TMM -> log2-CPM (same normalisation the provider used).
#   4. PCA (top-500 variable genes) and Pearson correlation heatmaps for
#      (a) all 40 samples and (b) the 16 WT samples that match the CUT&RUN.
#   5. Replicate concordance: each sample's mean correlation to its own
#      replicates; samples well below the rest are FLAGGED (not removed).
#   6. For flagged samples: genes that differ most from their replicates and
#      a lineage-marker heatmap, so the decision to keep/drop can be made.
#   7. Sensitivity PCA of WT samples without the flagged replicates.
#
# Nothing is removed here: the keep/drop decision is left to the PI and is
# set later in config (exclude list) for the DE/integration scripts.
#
# Usage:
#   Rscript 01_qc.R <expression_matrix.tsv> <Sample_info.csv> <outdir>
# =============================================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript 01_qc.R <expression_matrix.tsv> <Sample_info.csv> <outdir>")
matrix_file <- args[1]; info_file <- args[2]; outdir <- args[3]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

N_TOP_VAR   <- 500     # genes used for PCA
FLAG_NMAD   <- 3       # flag if replicate correlation is > 3 MADs below the median ...
FLAG_MIN_DROP <- 0.01  # ... AND at least 0.01 below the median (avoids flagging tiny differences)
set.seed(1)

# ---- 1. Read data ------------------------------------------------------------
m <- read.delim(matrix_file, check.names = FALSE, stringsAsFactors = FALSE)
info <- read.csv(info_file, stringsAsFactors = FALSE)

count_cols <- grep("_count$", colnames(m), value = TRUE)
counts <- as.matrix(m[, count_cols])
rownames(counts) <- m$gene_id
colnames(counts) <- sub("_count$", "", count_cols)            # ZSJJND_1 ...

genes <- data.frame(gene_id = m$gene_id,
                    gene_name = ifelse(is.na(m$gene_name) | m$gene_name == "", m$gene_id, m$gene_name),
                    gene_biotype = m$gene_biotype, stringsAsFactors = FALSE)

# drop ERCC spike-ins (essentially no reads in this dataset)
is_ercc <- grepl("^ERCC-", genes$gene_id)
cat(sprintf("ERCC spike-ins removed: %d rows (%.4f%% of counts)\n",
            sum(is_ercc), 100 * sum(counts[is_ercc, ]) / sum(counts)))
counts <- counts[!is_ercc, ]; genes <- genes[!is_ercc, ]

# link columns to Sample_info via the 'ZSJJND_<n>' prefix of 'filename'
info$lib <- sub("^(ZSJJND_[0-9]+)_.*$", "\\1", info$filename)
stopifnot(setequal(info$lib, colnames(counts)))
info <- info[match(colnames(counts), info$lib), ]

# readable labels: WT_Mesoderm_1, KO_mesPC_3, HBVP_2, Fibroblast_4
geno_short <- ifelse(info$genotype == "WTC11", "WT",
               ifelse(grepl("KMT2D", info$genotype), "KO", ""))
ct <- sub("Neural_Crest", "NeuralCrest", info$cell_type)
info$condition <- ifelse(geno_short == "", ct, paste(geno_short, ct, sep = "_"))
info$label <- paste(info$condition, info$replicate, sep = "_")
cond_levels <- c("WT_Mesoderm", "WT_NeuralCrest", "WT_mesPC", "WT_ncPC",
                 "KO_Mesoderm", "KO_NeuralCrest", "KO_mesPC", "KO_ncPC", "HBVP", "Fibroblast")
info$condition <- factor(info$condition, levels = cond_levels)
colnames(counts) <- info$label
ord <- order(info$condition, info$replicate)
info <- info[ord, ]; counts <- counts[, ord]
write.table(info[, c("label", "lib", "sample_id", "filename", "genotype", "cell_type", "replicate", "condition")],
            file.path(outdir, "sample_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

pal <- setNames(c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
                  "#66c2a5", "#fc8d62", "#8da0cb", "#f4a6cc", "#666666", "#b3b3b3"), cond_levels)

# ---- 2. Per-sample metrics -------------------------------------------------------
lib_size <- colSums(counts)
cpm_raw  <- sweep(counts, 2, lib_size, "/") * 1e6
pc  <- genes$gene_biotype == "protein_coding"
mt  <- grepl("^MT-", genes$gene_name)
top10_share <- apply(counts, 2, function(x) sum(sort(x, decreasing = TRUE)[1:10]) / sum(x))
metrics <- data.frame(
  label = info$label, condition = info$condition, lib = info$lib,
  counted_reads_M   = round(lib_size / 1e6, 2),
  genes_detected_cpm1 = colSums(cpm_raw >= 1),
  pct_protein_coding = round(100 * colSums(counts[pc, ]) / lib_size, 1),
  pct_mito           = round(100 * colSums(counts[mt, ]) / lib_size, 1),
  pct_top10_genes    = round(100 * top10_share, 1))

p <- ggplot(metrics, aes(label, counted_reads_M, fill = condition)) + geom_col() +
  scale_fill_manual(values = pal) + coord_flip() + theme_bw(base_size = 9) +
  labs(x = NULL, y = "Counted reads (millions, UMI-deduplicated)", title = "Library size")
ggsave(file.path(outdir, "library_size.png"), p, width = 6, height = 7, dpi = 200)

mlong <- rbind(data.frame(label = metrics$label, condition = metrics$condition, metric = "Genes detected (CPM >= 1)", value = metrics$genes_detected_cpm1),
               data.frame(label = metrics$label, condition = metrics$condition, metric = "% mitochondrial", value = metrics$pct_mito),
               data.frame(label = metrics$label, condition = metrics$condition, metric = "% protein-coding", value = metrics$pct_protein_coding),
               data.frame(label = metrics$label, condition = metrics$condition, metric = "% reads in top-10 genes", value = metrics$pct_top10_genes))
mlong$label <- factor(mlong$label, levels = rev(info$label))
p <- ggplot(mlong, aes(value, label, fill = condition)) + geom_col() + facet_wrap(~metric, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = pal) + theme_bw(base_size = 8) + labs(x = NULL, y = NULL, title = "Per-sample QC metrics")
ggsave(file.path(outdir, "sample_metrics.png"), p, width = 12, height = 7, dpi = 200)

# ---- 3. edgeR normalisation --------------------------------------------------------
norm_set <- function(cnt, grp) {
  y <- DGEList(cnt, group = grp, genes = genes)
  keep <- filterByExpr(y, group = grp)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)                               # TMM
  list(y = y, logcpm = cpm(y, log = TRUE, prior.count = 2))
}
all_n <- norm_set(counts, droplevels(info$condition))
wt <- grepl("^WT_", info$condition)
wt_n  <- norm_set(counts[, wt], droplevels(info$condition[wt]))
cat(sprintf("Genes kept by filterByExpr: all samples %d, WT samples %d\n", nrow(all_n$y), nrow(wt_n$y)))
metrics$TMM_norm_factor <- round(all_n$y$samples$norm.factors, 3)
write.table(metrics, file.path(outdir, "sample_metrics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_id = rownames(all_n$logcpm), gene_name = all_n$y$genes$gene_name, round(all_n$logcpm, 4), check.names = FALSE),
            file.path(outdir, "logCPM_TMM_all_samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 4. PCA and correlation -----------------------------------------------------------
run_pca <- function(lc, meta, tag, title) {
  v <- apply(lc, 1, var)
  top <- lc[order(v, decreasing = TRUE)[1:min(N_TOP_VAR, nrow(lc))], ]
  pca <- prcomp(t(top), center = TRUE, scale. = FALSE)
  ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  d <- data.frame(pca$x[, 1:4], label = meta$label, condition = meta$condition, rep = meta$replicate)
  write.table(cbind(d[, c("label", "condition")], round(pca$x[, 1:4], 3)), file.path(outdir, paste0("PCA_", tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  for (pp in list(c(1, 2), c(2, 3))) {
    a <- paste0("PC", pp[1]); b <- paste0("PC", pp[2])
    g <- ggplot(d, aes(.data[[a]], .data[[b]], colour = condition)) + geom_point(size = 3) +
      geom_text_repel(aes(label = rep), size = 3, show.legend = FALSE, max.overlaps = 50) +
      scale_colour_manual(values = pal) + theme_bw(base_size = 10) +
      labs(x = sprintf("%s (%.1f%%)", a, ve[pp[1]]), y = sprintf("%s (%.1f%%)", b, ve[pp[2]]),
           title = title, subtitle = sprintf("top %d variable genes, TMM log2-CPM; numbers = replicate", nrow(top)))
    ggsave(file.path(outdir, sprintf("PCA_%s_PC%d_PC%d.png", tag, pp[1], pp[2])), g, width = 7, height = 5.5, dpi = 200)
  }
  invisible(ve)
}
cor_heatmap <- function(lc, meta, tag, title) {
  cc <- cor(lc, method = "pearson")
  ann <- data.frame(condition = meta$condition, row.names = meta$label)
  png(file.path(outdir, paste0("correlation_heatmap_", tag, ".png")), width = 2000, height = 1800, res = 200)
  pheatmap(cc, annotation_col = ann, annotation_row = ann, annotation_colors = list(condition = pal[levels(droplevels(meta$condition))]),
           clustering_method = "average", display_numbers = ncol(cc) <= 16, number_format = "%.3f", fontsize = 7,
           fontsize_number = 5, main = title, border_color = NA)
  dev.off()
  write.table(round(cc, 4), file.path(outdir, paste0("correlation_", tag, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
  cc
}
run_pca(all_n$logcpm, info, "all", "PCA - all 40 samples")
run_pca(wt_n$logcpm, info[wt, ], "WT", "PCA - WT samples (match CUT&RUN)")
cc_all <- cor_heatmap(all_n$logcpm, info, "all", "Pearson correlation, TMM log2-CPM (all samples)")
cc_wt  <- cor_heatmap(wt_n$logcpm, info[wt, ], "WT", "Pearson correlation, TMM log2-CPM (WT samples)")

# ---- 5. Replicate concordance --------------------------------------------------------------
rep_tab <- do.call(rbind, lapply(split(seq_len(nrow(info)), info$condition), function(ix) {
  if (length(ix) < 2) return(NULL)
  sub <- cc_all[info$label[ix], info$label[ix]]
  data.frame(label = info$label[ix], condition = info$condition[ix],
             mean_r_to_replicates = sapply(seq_along(ix), function(i) mean(sub[i, -i])),
             min_r_to_replicates  = sapply(seq_along(ix), function(i) min(sub[i, -i])))
}))
med <- median(rep_tab$mean_r_to_replicates); md <- mad(rep_tab$mean_r_to_replicates)
rep_tab$drop_vs_median <- round(med - rep_tab$mean_r_to_replicates, 4)
rep_tab$flag <- rep_tab$drop_vs_median > max(FLAG_NMAD * md, FLAG_MIN_DROP)
# nearest other condition (does an outlier look like another cell type?)
cond_means <- sapply(split(info$label, info$condition), function(l) rowMeans(all_n$logcpm[, l, drop = FALSE]))
rep_tab$closest_condition_excl_self <- sapply(seq_len(nrow(rep_tab)), function(i) {
  r <- cor(all_n$logcpm[, rep_tab$label[i]], cond_means)[1, ]
  r <- r[names(r) != as.character(rep_tab$condition[i])]; names(which.max(r)) })
rep_tab[, 3:5] <- round(rep_tab[, 3:5], 4)
write.table(rep_tab, file.path(outdir, "replicate_concordance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("Replicate correlation: median %.4f, MAD %.4f; flag threshold drop > %.4f\n", med, md, max(FLAG_NMAD * md, FLAG_MIN_DROP)))
flagged <- as.character(rep_tab$label[rep_tab$flag])
cat("Flagged replicates:", if (length(flagged)) paste(flagged, collapse = ", ") else "none", "\n")

rep_tab$label <- factor(rep_tab$label, levels = rev(info$label))
g <- ggplot(rep_tab, aes(mean_r_to_replicates, label, colour = condition, shape = flag)) + geom_point(size = 2.5) +
  geom_vline(xintercept = med - max(FLAG_NMAD * md, FLAG_MIN_DROP), linetype = 2, colour = "grey40") +
  scale_colour_manual(values = pal) + scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4)) +
  theme_bw(base_size = 8) + labs(x = "Mean Pearson r to own replicates", y = NULL,
  title = "Replicate concordance", subtitle = "dashed = flag threshold; x = flagged")
ggsave(file.path(outdir, "replicate_concordance.png"), g, width = 6, height = 7, dpi = 200)

# ---- 6. What differs in flagged samples -------------------------------------------------------
markers <- list(
  Pluripotency = c("POU5F1", "NANOG", "SOX2", "LIN28A"),
  Mesoderm     = c("TBXT", "MIXL1", "MESP1", "HAND1", "FOXF1", "KDR", "PDGFRA"),
  NeuralCrest  = c("SOX10", "PAX3", "TFAP2A", "FOXD3", "NGFR", "SOX9"),
  Pericyte     = c("PDGFRB", "CSPG4", "RGS5", "MCAM", "KCNJ8", "ABCC9", "NOTCH3"),
  SMC_Fibro    = c("ACTA2", "TAGLN", "MYH11", "CNN1", "COL1A1", "DCN", "LUM"),
  HOX          = c("HOXA9", "HOXA10", "HOXB7", "HOXC10", "HOXD10"),
  Proliferation= c("MKI67", "TOP2A"),
  Stress       = c("FOS", "JUN", "HSPA1A", "DDIT3"))
mk <- unlist(markers); mk_grp <- rep(names(markers), lengths(markers))
lc_wt <- wt_n$logcpm; idx <- match(mk, wt_n$y$genes$gene_name); ok <- !is.na(idx)
hm <- lc_wt[idx[ok], ]; rownames(hm) <- mk[ok]
ann_c <- data.frame(condition = info$condition[wt], flagged = ifelse(info$label[wt] %in% flagged, "yes", "no"), row.names = info$label[wt])
ann_r <- data.frame(set = mk_grp[ok], row.names = mk[ok])
png(file.path(outdir, "marker_heatmap_WT.png"), width = 1900, height = 2300, res = 200)
pheatmap(hm, scale = "row", cluster_rows = FALSE, cluster_cols = FALSE, annotation_col = ann_c, annotation_row = ann_r,
         annotation_colors = list(condition = pal[levels(droplevels(info$condition[wt]))], flagged = c(no = "white", yes = "black")),
         gaps_col = cumsum(table(droplevels(info$condition[wt]))), gaps_row = cumsum(table(factor(mk_grp[ok], levels = names(markers)))),
         fontsize = 7, border_color = NA, main = "Lineage markers (row z-score of TMM log2-CPM), WT samples")
dev.off()
write.table(data.frame(set = mk_grp[ok], gene = mk[ok], round(hm, 3), check.names = FALSE),
            file.path(outdir, "marker_logCPM_WT.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

for (s in flagged) {
  cond <- as.character(info$condition[info$label == s])
  others <- setdiff(info$label[info$condition == cond], s)
  lc <- all_n$logcpm
  d <- data.frame(gene_id = rownames(lc), gene_name = all_n$y$genes$gene_name,
                  logCPM_sample = lc[, s], logCPM_other_reps = rowMeans(lc[, others]),
                  sd_other_reps = apply(lc[, others], 1, sd))
  d$log2FC_vs_other_reps <- d$logCPM_sample - d$logCPM_other_reps
  d <- d[order(-abs(d$log2FC_vs_other_reps)), ]
  write.table(head(d, 500), file.path(outdir, paste0("outlier_genes_", s, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  top <- rbind(head(d[d$log2FC_vs_other_reps > 0, ], 20), head(d[d$log2FC_vs_other_reps < 0, ], 20))
  top$gene_name <- factor(top$gene_name, levels = rev(unique(top$gene_name)))
  g <- ggplot(top, aes(log2FC_vs_other_reps, gene_name, fill = log2FC_vs_other_reps > 0)) + geom_col() +
    scale_fill_manual(values = c(`TRUE` = "#b2182b", `FALSE` = "#2166ac"), guide = "none") + theme_bw(base_size = 8) +
    labs(x = sprintf("log2 fold change, %s vs mean of other %s replicates", s, cond), y = NULL,
         title = sprintf("%s: genes most different from its replicates", s), subtitle = "top 20 up and 20 down (filtered genes, TMM log2-CPM)")
  ggsave(file.path(outdir, paste0("outlier_genes_", s, ".png")), g, width = 6.5, height = 7, dpi = 200)
}

# ---- 6b. Within-group heterogeneity of any group with flagged replicates ---------------------
# Data-driven: the genes that vary most between replicates of that group, shown next to related groups,
# so it is visible whether a replicate looks like another cell type (e.g. fibroblast-like, HOX+ like mesPC).
for (cond in unique(as.character(rep_tab$condition[rep_tab$flag]))) {
  lc <- all_n$logcpm; reps <- info$label[info$condition == cond]
  v <- apply(lc[, reps], 1, var); v <- v[rowMeans(lc[, reps]) > 1 | apply(lc[, reps], 1, max) > 3]
  top <- names(sort(v, decreasing = TRUE))[1:60]
  show <- info$label[info$condition %in% c(cond, "WT_mesPC", "WT_ncPC", "KO_ncPC", "KO_mesPC", "HBVP", "Fibroblast")]
  hm <- lc[top, show]; rownames(hm) <- make.unique(all_n$y$genes$gene_name[match(top, rownames(lc))])
  ann <- data.frame(condition = info$condition[match(show, info$label)], row.names = show)
  png(file.path(outdir, paste0("heterogeneity_", cond, ".png")), width = 2300, height = 2600, res = 200)
  pheatmap(hm, scale = "row", cluster_cols = FALSE, clustering_method = "average", annotation_col = ann,
           annotation_colors = list(condition = pal[levels(droplevels(ann$condition))]),
           gaps_col = cumsum(table(droplevels(ann$condition))), fontsize = 7, border_color = NA,
           main = sprintf("Top 60 genes varying between %s replicates (row z-score, TMM log2-CPM)", cond))
  dev.off()
  write.table(data.frame(gene_id = top, gene_name = rownames(hm), round(hm, 3), check.names = FALSE),
              file.path(outdir, paste0("heterogeneity_", cond, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}

# ---- 7. Sensitivity: WT PCA without flagged replicates ------------------------------------------
wt_flagged <- intersect(flagged, info$label[wt])
if (length(wt_flagged)) {
  keep_s <- wt & !(info$label %in% wt_flagged)
  n2 <- norm_set(counts[, keep_s], droplevels(info$condition[keep_s]))
  run_pca(n2$logcpm, info[keep_s, ], "WT_without_flagged",
          paste("PCA - WT samples without", paste(wt_flagged, collapse = ", ")))
}

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done. Outputs in", outdir, "\n")
