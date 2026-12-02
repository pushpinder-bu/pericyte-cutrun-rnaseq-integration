#!/usr/bin/env Rscript
# =============================================================================
# 09b_tf_activity.R - transcription-factor activity from RNA-seq (are a TF's targets expressed / changed?)
#
# Regulons: DoRothEA human, confidence A-C (curated + ChIP-seq + motif-supported TF-target links, with
#   activating/repressing mode of regulation), TFs with >= 5 targets measured.
# Method:  decoupleR univariate linear model (ulm): a TF is "active" when its activated targets go up and its
#   repressed targets go down together, more than other genes.
#   - per comparison: on the edgeR statistic of every gene, t = sign(log2FC) x z(P) from 03_de_edger.R
#       ncPC vs mesPC   (score > 0 = more active in ncPC)
#       Mesoderm vs mesPC (score > 0 = more active in Mesoderm)
#   - per sample: on TMM log2-CPM centred per gene across the 12 WT samples (for heatmaps)
# TF table: for every DoRothEA TF - expression (mean CPM per cell type), DE in both comparisons, promoter
#   chromatin state per cell type (MANE promoters), and activity scores. 10_tf_integration.R adds the motifs.
#
# Usage: Rscript 09b_tf_activity.R <DE_dir> <promoter_state_per_gene.tsv (MANE)> <dorothea_hs.rda> <outdir>
# =============================================================================
suppressPackageStartupMessages({ library(decoupleR); library(data.table); library(ggplot2); library(pheatmap) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 09b_tf_activity.R <DE_dir> <promoter_state_per_gene.tsv> <dorothea_hs.rda> <outdir>")
de_dir <- args[1]; state_file <- args[2]; regulon_file <- args[3]; outdir <- args[4]
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
CONTRASTS <- c(ncPC_vs_mesPC = "DE_ncPC_vs_mesPC.tsv", Mesoderm_vs_mesPC = "DE_Mesoderm_vs_mesPC.tsv")
GROUPS <- c("Mesoderm", "mesPC", "ncPC")

e <- new.env(); load(regulon_file, envir = e); net <- as.data.table(get(ls(e)[1], envir = e))
net <- net[confidence %in% c("A", "B", "C"), .(source = tf, target, mor = as.numeric(mor), confidence)]
cat(sprintf("DoRothEA A-C: %d TFs, %d interactions\n", uniqueN(net$source), nrow(net)))

# ---- per comparison ----------------------------------------------------------------------------------
acts <- rbindlist(lapply(names(CONTRASTS), function(cn) {
  d <- fread(file.path(de_dir, CONTRASTS[[cn]]))
  d[, stat := sign(log2FC) * qnorm(pmax(PValue, 1e-300) / 2, lower.tail = FALSE)]
  d <- d[order(-abs(stat))][!duplicated(gene_name)]
  m <- matrix(d$stat, ncol = 1, dimnames = list(d$gene_name, cn))
  r <- as.data.table(run_ulm(mat = m, net = net, .source = "source", .target = "target", .mor = "mor", minsize = 5))
  r[, padj := p.adjust(p_value, "BH")]
  r[, .(TF = source, comparison = condition, activity = round(score, 3), p_value = signif(p_value, 4), padj = signif(padj, 4))] }))
fwrite(acts, file.path(outdir, "tf_activity_comparisons.tsv"), sep = "\t")
print(acts[padj < 0.05, .N, by = .(comparison, direction = ifelse(activity > 0, "first group", "mesPC"))])

# ---- per sample ----------------------------------------------------------------------------------------------
lc <- fread(file.path(de_dir, "logCPM_TMM_WT.tsv"))
lc <- lc[!duplicated(gene_name)]
mat <- as.matrix(lc[, -(1:2)]); rownames(mat) <- lc$gene_name
mat <- mat - rowMeans(mat)
ps <- as.data.table(run_ulm(mat = mat, net = net, .source = "source", .target = "target", .mor = "mor", minsize = 5))
psw <- dcast(ps, source ~ condition, value.var = "score"); setnames(psw, "source", "TF")
psw <- psw[, c("TF", colnames(mat)), with = FALSE]
fwrite(psw, file.path(outdir, "tf_activity_per_sample.tsv"), sep = "\t")

# ---- TF table: expression, DE, promoter state, activity ---------------------------------------------------------
tfs <- sort(unique(net$source))
cpm <- 2^as.matrix(lc[, -(1:2)]); rownames(cpm) <- lc$gene_name
meancpm <- sapply(GROUPS, function(g) rowMeans(cpm[, grep(paste0("^", g, "_"), colnames(cpm)), drop = FALSE]))
tab <- data.table(TF = tfs, n_targets = as.integer(table(net$source)[tfs]))
for (g in GROUPS) tab[[paste0("meanCPM_", g)]] <- round(meancpm[match(tfs, rownames(meancpm)), g], 2)
for (cn in names(CONTRASTS)) {
  d <- fread(file.path(de_dir, CONTRASTS[[cn]]))[!duplicated(gene_name)]
  i <- match(tfs, d$gene_name)
  tab[[paste0("RNA_log2FC_", cn)]] <- d$log2FC[i]; tab[[paste0("RNA_FDR_", cn)]] <- d$FDR[i]; tab[[paste0("RNA_DE_", cn)]] <- d$DE[i]
  a <- acts[comparison == cn]; j <- match(tfs, a$TF)
  tab[[paste0("activity_", cn)]] <- a$activity[j]; tab[[paste0("activity_padj_", cn)]] <- a$padj[j]
}
st <- fread(state_file)
for (ct in c("Mesoderm", "mesPericyte", "ncPericyte")) tab[[paste0("promoter_", ct)]] <- st[[paste0("state_", ct)]][match(tfs, st$gene)]
fwrite(tab, file.path(outdir, "tf_table_rna.tsv"), sep = "\t", na = "")

# ---- figures ---------------------------------------------------------------------------------------------------------
for (cn in names(CONTRASTS)) {
  a <- acts[comparison == cn & padj < 0.05][order(-abs(activity))]
  top <- rbind(head(a[activity > 0], 20), head(a[activity < 0], 20))
  if (!nrow(top)) next
  first <- sub("_vs_mesPC", "", cn)
  top[, TF := factor(TF, levels = TF[order(activity)])]
  i <- match(as.character(top$TF), tab$TF)
  cpm_here <- ifelse(top$activity > 0, tab[[paste0("meanCPM_", first)]][i], tab$meanCPM_mesPC[i])
  top[, expressed := ifelse(!is.na(cpm_here) & cpm_here >= 1, "TF expressed (CPM >= 1)", "TF not expressed")]
  g <- ggplot(top, aes(activity, TF, fill = activity > 0, alpha = expressed)) + geom_col() + geom_vline(xintercept = 0) +
    scale_fill_manual(values = c(`TRUE` = "#e7298a", `FALSE` = "#7570b3"), labels = c(`TRUE` = paste("more active in", first), `FALSE` = "more active in mesPC"), name = NULL) +
    scale_alpha_manual(values = c("TF expressed (CPM >= 1)" = 1, "TF not expressed" = 0.35), name = NULL) +
    theme_bw(base_size = 9) + labs(x = "TF activity score (decoupleR ulm on DoRothEA A-C targets)", y = NULL,
    title = sprintf("TF activity from target-gene expression: %s vs mesPC", first), subtitle = "top 20 per direction, FDR < 0.05; faded = TF itself not expressed in that cell type")
  ggsave(file.path(outdir, sprintf("Fig_tf_activity_%s.png", cn)), g, width = 7.5, height = 7.5, dpi = 200)
}
sel <- unique(acts[padj < 0.05][order(-abs(activity)), head(TF, 30), by = comparison]$V1)
if (length(sel) > 2) {
  hm <- as.matrix(psw[match(sel, TF), -1]); rownames(hm) <- sel
  ann <- data.frame(cell_type = sub("_[0-9]+$", "", colnames(hm)), row.names = colnames(hm))
  png(file.path(outdir, "Fig_tf_activity_heatmap.png"), width = 1500, height = 2600, res = 200)
  pheatmap(hm, cluster_cols = FALSE, gaps_col = c(4, 8), annotation_col = ann, fontsize_row = 6.5, border_color = NA,
           annotation_colors = list(cell_type = c(Mesoderm = "#1b9e77", mesPC = "#7570b3", ncPC = "#e7298a")),
           color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(51), breaks = seq(-max(abs(hm)), max(abs(hm)), length.out = 52),
           main = "TF activity per sample (top TFs from both comparisons)")
  dev.off()
}
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done.\n")
