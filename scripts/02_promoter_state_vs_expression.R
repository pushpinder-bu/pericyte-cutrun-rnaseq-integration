#!/usr/bin/env Rscript
# =============================================================================
# 02_promoter_state_vs_expression.R  -  does promoter chromatin predict expression?
#
# Cell types: Mesoderm, mesPericyte (mesPC), ncPericyte (ncPC). WT only.
#   NeuralCrest is left out for now (its H3K27me3 CUT&RUN is under-sequenced;
#   new data are coming). Add it to CELL_TYPES below when that data is in.
#   All 4 WT replicates per cell type are kept (PI decision after QC).
#
# Chromatin (from the CUT&RUN analysis, one sample per cell type & mark):
#   - promoter calls: <overlap_dir>/H3K4me3_genes_matrix.tsv, H3K27me3_genes_matrix.tsv
#     (1 = MACS2 H3K4me3 peak / H3K27me3 domain overlaps the promoter, TSS +/- 2.5 kb,
#      protein-coding genes; universe = <overlap_dir>/beds/promoters_pc.bed)
#   - promoter read counts: <signal_dir>/counts_promoters.txt (featureCounts, same promoters,
#     H3K4me3 / H3K27me3 / IgG) + library_sizes.tsv
# RNA: provider featureCounts matrix -> TMM (norm factors from filterByExpr genes) ->
#      log2-CPM for ALL protein-coding genes (silent genes must stay in), mean of the 4 replicates.
#
# Analyses
#   1. Promoter state per gene and cell type: H3K4me3 only (active), bivalent, H3K27me3 only
#      (repressed), unmarked. Expression by state (violin + % expressed).
#   2. Quantitative: promoter H3K4me3 / H3K27me3 signal (log2 CPM over IgG) vs expression,
#      Spearman rho, decile curves, and a 2D K4 x K27 grid of median expression.
#   3. Discordant genes (for review): H3K4me3-only but silent; H3K27me3-only but expressed.
#      For ncPC the per-replicate values are given, because the 4 replicates differ (see QC).
#   4. HOX + lineage gene table: state and expression per cell type.
#
# Usage:
#   Rscript 02_promoter_state_vs_expression.R <expression_matrix.tsv> <Sample_info.csv> \
#           <overlap_dir> <signal_dir> <outdir>
# =============================================================================

suppressPackageStartupMessages({ library(edgeR); library(ggplot2); library(pheatmap) })
set.seed(1)   # random tie-breaking when splitting promoter signal into deciles/quintiles

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("Usage: Rscript 02_promoter_state_vs_expression.R <expression_matrix.tsv> <Sample_info.csv> <overlap_dir> <signal_dir> <outdir> [mane|gene_start]")
matrix_file <- args[1]; info_file <- args[2]; overlap_dir <- args[3]; signal_dir <- args[4]; outdir <- args[5]
PROMOTERS <- if (length(args) >= 6) args[6] else "mane"     # 'mane' (default) or 'gene_start' (original promoters)
stopifnot(PROMOTERS %in% c("mane", "gene_start"))
cat("Promoter definition:", PROMOTERS, "\n")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# CUT&RUN name -> RNA-seq cell_type in Sample_info.csv
CELL_TYPES <- c(Mesoderm = "Mesoderm", mesPericyte = "mesPC", ncPericyte = "ncPC")
EXPRESSED_CPM <- 1      # "expressed" = mean CPM >= 1
SILENT_CPM    <- 1      # discordant "active but silent": CPM < 1
HIGH_CPM      <- 10     # discordant "repressed but expressed": CPM >= 10
STATE_LEVELS  <- c("H3K4me3 only", "Bivalent", "H3K27me3 only", "Unmarked")
STATE_COLS    <- c("H3K4me3 only" = "#1b7837", "Bivalent" = "#9970ab", "H3K27me3 only" = "#b2182b", "Unmarked" = "#969696")

# ---- RNA: mean log2-CPM per cell type (WT) ----------------------------------------------
m <- read.delim(matrix_file, check.names = FALSE, stringsAsFactors = FALSE)
m <- m[!grepl("^ERCC-", m$gene_id), ]
info <- read.csv(info_file, stringsAsFactors = FALSE)
info$lib <- sub("^(ZSJJND_[0-9]+)_.*$", "\\1", info$filename)
info <- info[info$genotype == "WTC11" & info$cell_type %in% CELL_TYPES, ]
counts <- as.matrix(m[, paste0(info$lib, "_count")]); rownames(counts) <- m$gene_id
colnames(counts) <- paste(info$cell_type, info$replicate, sep = "_")

y <- DGEList(counts, group = info$cell_type)
keep <- filterByExpr(y, group = info$cell_type)
nf <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])$samples$norm.factors   # TMM from expressed genes
y$samples$norm.factors <- nf                                                  # applied to all genes
lcpm <- cpm(y, log = TRUE, prior.count = 2)

if (PROMOTERS == "mane") {
  # ---- MANE promoters (00b_mane_promoters_cutrun.qsub): keyed by Ensembl gene_id ----------------
  # Rows are labelled by gene name (made unique with the gene_id when a name repeats); gene_id is kept.
  prom_bed <- read.delim(file.path(overlap_dir, "beds", "promoters_mane.bed"), header = FALSE,
                         col.names = c("chr", "start", "end", "gene_id", "gene_name", "strand", "tss_source"))
  prom_bed$label <- prom_bed$gene_name
  d <- prom_bed$label %in% prom_bed$label[duplicated(prom_bed$label)]
  prom_bed$label[d] <- paste0(prom_bed$gene_name[d], "_", prom_bed$gene_id[d])
  id2label <- setNames(prom_bed$label, prom_bed$gene_id)
  cat(sprintf("MANE promoters: %d (TSS from MANE Select: %d, gene start: %d)\n", nrow(prom_bed),
              sum(prom_bed$tss_source == "MANE_Select"), sum(prom_bed$tss_source != "MANE_Select")))
  ids <- intersect(prom_bed$gene_id, rownames(lcpm))
  lcpm <- lcpm[ids, ]; rownames(lcpm) <- id2label[ids]
  universe <- unname(id2label)
  read_calls <- function(mark) {
    x <- read.delim(file.path(overlap_dir, paste0(mark, "_genes_matrix_mane.tsv")), check.names = FALSE)
    calls <- matrix(0L, length(universe), length(CELL_TYPES), dimnames = list(universe, names(CELL_TYPES)))
    x <- x[x$gene_id %in% names(id2label), ]
    calls[id2label[x$gene_id], names(CELL_TYPES)] <- as.matrix(x[, names(CELL_TYPES)])
    calls
  }
  counts_file <- file.path(signal_dir, "counts_promoters_mane_O.txt"); exclude_quant <- character(0)
} else {
  # ---- original promoters (GTF gene start), keyed by gene name -----------------------------------
  pc <- m$gene_biotype == "protein_coding" & !is.na(m$gene_name) & m$gene_name != ""
  lcpm <- lcpm[pc, ]; gname <- m$gene_name[pc]
  o <- order(-rowMeans(lcpm)); lcpm <- lcpm[o, ]; gname <- gname[o]          # one row per name: highest expressed id
  dup <- duplicated(gname); id_kept <- rownames(lcpm)[!dup]; lcpm <- lcpm[!dup, ]; rownames(lcpm) <- gname[!dup]
  universe <- unique(read.delim(file.path(overlap_dir, "beds", "promoters_pc.bed"), header = FALSE)$V4)
  id2label <- setNames(gname[!dup], id_kept)
  read_calls <- function(mark) {
    x <- read.delim(file.path(overlap_dir, paste0(mark, "_genes_matrix.tsv")), check.names = FALSE)
    calls <- matrix(0L, length(universe), length(CELL_TYPES), dimnames = list(universe, names(CELL_TYPES)))
    x <- x[x$gene %in% universe, ]
    calls[x$gene, names(CELL_TYPES)] <- as.matrix(x[, names(CELL_TYPES)])
    calls
  }
  # prefer the -O recount; with the original count (no -O) promoters overlapping another promoter lost reads
  prom_bed <- read.delim(file.path(overlap_dir, "beds", "promoters_pc.bed"), header = FALSE, col.names = c("chr", "start", "end", "gene"))
  prom_bed <- prom_bed[order(prom_bed$chr, prom_bed$start), ]
  overlapping <- unique(unlist(lapply(split(prom_bed, prom_bed$chr), function(d) {
    hits <- which(d$start[-1] < cummax(d$end)[-nrow(d)]) + 1
    if (!length(hits)) return(character(0))
    prev <- sapply(hits, function(i) d$gene[which.max(d$end[1:(i - 1)])])
    c(d$gene[hits], prev) })))
  counts_file <- file.path(signal_dir, "counts_promoters_O.txt"); exclude_quant <- character(0)
  if (!file.exists(counts_file)) { counts_file <- file.path(signal_dir, "counts_promoters.txt"); exclude_quant <- overlapping }
}
expr <- sapply(CELL_TYPES, function(ct) rowMeans(lcpm[, grep(paste0("^", ct, "_"), colnames(lcpm)), drop = FALSE]))
colnames(expr) <- names(CELL_TYPES)
k4 <- read_calls("H3K4me3"); k27 <- read_calls("H3K27me3")
cat(sprintf("Promoter signal from %s%s\n", basename(counts_file),
            if (length(exclude_quant)) sprintf(" (no -O: %d overlapping promoters left out of the signal part)", length(exclude_quant)) else ""))
lines <- readLines(counts_file)
pcnt <- read.delim(text = lines[grep("^Geneid", lines):length(lines)], check.names = FALSE)
colnames(pcnt) <- sub("\\.sorted.*$", "", basename(colnames(pcnt)))   # full BAM paths -> sample names
stopifnot(all(paste0(rep(names(CELL_TYPES), 3), "ptWTC11pt", rep(c("H3K4me3", "H3K27me3", "IgG"), each = length(CELL_TYPES))) %in% colnames(pcnt)))
if (PROMOTERS == "mane") pcnt$Geneid <- id2label[pcnt$Geneid]
libs <- read.delim(file.path(signal_dir, "library_sizes.tsv"))
libsize <- setNames(libs$total_reads, libs$sample)
col_of <- function(ct, mark) paste0(ct, "ptWTC11pt", mark)
sig <- function(ct, mark) {   # log2 (CPM mark + 0.5) / (CPM IgG + 0.5), promoter TSS +/- 2.5 kb
  a <- pcnt[[col_of(ct, mark)]] / libsize[col_of(ct, mark)] * 1e6
  b <- pcnt[[col_of(ct, "IgG")]] / libsize[col_of(ct, "IgG")] * 1e6
  setNames(log2((a + 0.5) / (b + 0.5)), pcnt$Geneid)
}

# ---- Build one long table: gene x cell type ---------------------------------------------------
genes <- intersect(universe, rownames(expr))
cat(sprintf("Protein-coding promoters: %d; with RNA expression: %d (%.1f%%)\n",
            length(universe), length(genes), 100 * length(genes) / length(universe)))
state_of <- function(a, b) factor(ifelse(a == 1 & b == 0, "H3K4me3 only", ifelse(a == 1 & b == 1, "Bivalent",
                                   ifelse(a == 0 & b == 1, "H3K27me3 only", "Unmarked"))), levels = STATE_LEVELS)
long <- do.call(rbind, lapply(names(CELL_TYPES), function(ct) {
  data.frame(gene = genes, cell_type = ct,
             state = state_of(k4[genes, ct], k27[genes, ct]),
             log2CPM = expr[genes, ct], CPM = round(2^expr[genes, ct], 2),
             K4_signal = sig(ct, "H3K4me3")[genes], K27_signal = sig(ct, "H3K27me3")[genes])
}))
long$K4_signal[long$gene %in% exclude_quant] <- NA; long$K27_signal[long$gene %in% exclude_quant] <- NA
lq <- long[!is.na(long$K4_signal), ]                      # genes used in the quantitative part
long$cell_type <- factor(long$cell_type, levels = names(CELL_TYPES))
long$expressed <- long$CPM >= EXPRESSED_CPM

# wide table: one row per gene
label2id <- setNames(names(id2label), id2label)
wide <- data.frame(gene = genes, gene_id = unname(label2id[genes]))
for (ct in names(CELL_TYPES)) {
  s <- long[long$cell_type == ct, ]
  wide[[paste0("state_", ct)]] <- as.character(s$state)
  wide[[paste0("CPM_", ct)]] <- s$CPM
  wide[[paste0("H3K4me3_log2_over_IgG_", ct)]] <- round(s$K4_signal, 3)
  wide[[paste0("H3K27me3_log2_over_IgG_", ct)]] <- round(s$K27_signal, 3)
}
write.table(wide, file.path(outdir, "promoter_state_expression_per_gene.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 1. Expression by state ---------------------------------------------------------------------
summ <- do.call(rbind, lapply(split(long, list(long$cell_type, long$state), drop = TRUE), function(d)
  data.frame(cell_type = d$cell_type[1], state = d$state[1], n_genes = nrow(d),
             pct_of_genes = NA, median_CPM = round(median(d$CPM), 2),
             pct_expressed_CPM1 = round(100 * mean(d$expressed), 1))))
summ$pct_of_genes <- round(100 * summ$n_genes / ave(summ$n_genes, summ$cell_type, FUN = sum), 1)
summ <- summ[order(summ$cell_type, summ$state), ]
# Wilcoxon test of each state vs unmarked, per cell type
summ$wilcox_p_vs_unmarked <- apply(summ, 1, function(r) {
  if (r["state"] == "Unmarked") return(NA)
  a <- long$log2CPM[long$cell_type == r["cell_type"] & long$state == r["state"]]
  b <- long$log2CPM[long$cell_type == r["cell_type"] & long$state == "Unmarked"]
  signif(wilcox.test(a, b)$p.value, 3) })
write.table(summ, file.path(outdir, "expression_by_promoter_state.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)

lab <- summ; lab$txt <- sprintf("n=%s\n%.0f%% expr.", format(lab$n_genes, big.mark = ","), lab$pct_expressed_CPM1)
g <- ggplot(long, aes(state, log2CPM, fill = state)) +
  geom_violin(scale = "width", colour = NA, alpha = 0.85) + geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  geom_hline(yintercept = log2(EXPRESSED_CPM), linetype = 2, colour = "grey40") +
  geom_text(data = lab, aes(state, max(long$log2CPM) + 1.2, label = txt), size = 2.6, inherit.aes = FALSE) +
  facet_wrap(~cell_type, nrow = 1) + scale_fill_manual(values = STATE_COLS, guide = "none") +
  theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(x = "Promoter state (TSS +/- 2.5 kb, CUT&RUN peaks/domains)", y = "RNA expression, log2 CPM (mean of 4 WT replicates)",
       title = "Expression of protein-coding genes by promoter chromatin state",
       subtitle = sprintf("dashed line = CPM %g; %% expr. = genes with CPM >= %g", EXPRESSED_CPM, EXPRESSED_CPM))
ggsave(file.path(outdir, "Fig1_expression_by_promoter_state.png"), g, width = 11, height = 5.5, dpi = 200)
ggsave(file.path(outdir, "Fig1_expression_by_promoter_state.pdf"), g, width = 11, height = 5.5)

# ---- 2. Quantitative signal vs expression ---------------------------------------------------------
cors <- do.call(rbind, lapply(names(CELL_TYPES), function(ct) { d <- lq[lq$cell_type == ct, ]
  data.frame(cell_type = ct,
             spearman_H3K4me3 = round(cor(d$K4_signal, d$log2CPM, method = "spearman"), 3),
             spearman_H3K27me3 = round(cor(d$K27_signal, d$log2CPM, method = "spearman"), 3), n_genes = nrow(d)) }))
write.table(cors, file.path(outdir, "signal_expression_spearman.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cors, row.names = FALSE)

dec <- do.call(rbind, lapply(names(CELL_TYPES), function(ct) { d <- lq[lq$cell_type == ct, ]
  do.call(rbind, lapply(c(H3K4me3 = "K4_signal", H3K27me3 = "K27_signal"), function(col) {
    q <- cut(rank(d[[col]], ties.method = "random"), 10, labels = 1:10)
    data.frame(cell_type = ct, mark = ifelse(col == "K4_signal", "H3K4me3", "H3K27me3"), decile = as.integer(q), y = d$log2CPM) })) }))
dsum <- aggregate(y ~ cell_type + mark + decile, dec, function(v) c(med = median(v), lo = quantile(v, 0.25), hi = quantile(v, 0.75)))
dsum <- data.frame(dsum[, 1:3], dsum$y); colnames(dsum)[4:6] <- c("median", "q25", "q75")
dsum$cell_type <- factor(dsum$cell_type, levels = names(CELL_TYPES))
g <- ggplot(dsum, aes(decile, median, colour = cell_type, fill = cell_type)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.9) + geom_point(size = 1.8) +
  facet_wrap(~mark) + scale_x_continuous(breaks = 1:10) +
  scale_colour_manual(values = c(Mesoderm = "#1b9e77", mesPericyte = "#7570b3", ncPericyte = "#e7298a")) +
  scale_fill_manual(values = c(Mesoderm = "#1b9e77", mesPericyte = "#7570b3", ncPericyte = "#e7298a")) +
  theme_bw(base_size = 10) +
  labs(x = "Promoter signal decile (1 = lowest, log2 CPM over IgG)", y = "RNA log2 CPM (median, IQR band)", colour = NULL, fill = NULL,
       title = sprintf("Promoter mark signal vs expression (%s promoters)", format(cors$n_genes[1], big.mark = ",")),
       subtitle = paste(sprintf("%s: rho K4 = %.2f, K27 = %.2f", cors$cell_type, cors$spearman_H3K4me3, cors$spearman_H3K27me3), collapse = "   "))
ggsave(file.path(outdir, "Fig2_signal_deciles_vs_expression.png"), g, width = 10, height = 4.5, dpi = 200)
ggsave(file.path(outdir, "Fig2_signal_deciles_vs_expression.pdf"), g, width = 10, height = 4.5)

# 2D grid: K4 quintile x K27 quintile -> median expression
grid <- do.call(rbind, lapply(names(CELL_TYPES), function(ct) { d <- lq[lq$cell_type == ct, ]
  d$K4q <- cut(rank(d$K4_signal, ties.method = "random"), 5, labels = 1:5)
  d$K27q <- cut(rank(d$K27_signal, ties.method = "random"), 5, labels = 1:5)
  a <- aggregate(log2CPM ~ K4q + K27q, d, median); a$n <- aggregate(log2CPM ~ K4q + K27q, d, length)$log2CPM
  a$cell_type <- ct; a }))
grid$cell_type <- factor(grid$cell_type, levels = names(CELL_TYPES))
g <- ggplot(grid, aes(K4q, K27q, fill = log2CPM)) + geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.1f\nn=%d", log2CPM, n)), size = 2.3) + facet_wrap(~cell_type) +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = median(grid$log2CPM)) +
  theme_bw(base_size = 10) + labs(x = "H3K4me3 promoter signal quintile", y = "H3K27me3 promoter signal quintile",
  fill = "median\nlog2 CPM", title = "Median expression by combined H3K4me3 and H3K27me3 promoter signal")
ggsave(file.path(outdir, "Fig3_K4_K27_grid_expression.png"), g, width = 11, height = 4.2, dpi = 200)
ggsave(file.path(outdir, "Fig3_K4_K27_grid_expression.pdf"), g, width = 11, height = 4.2)

# ---- 3. Discordant genes ---------------------------------------------------------------------------
ncpc_reps <- 2^lcpm[, grep("^ncPC_", colnames(lcpm)), drop = FALSE]
disc <- do.call(rbind, lapply(names(CELL_TYPES), function(ct) {
  d <- long[long$cell_type == ct, ]
  rbind(transform(d[d$state == "H3K4me3 only" & d$CPM < SILENT_CPM, ], category = sprintf("H3K4me3 only, CPM < %g", SILENT_CPM)),
        transform(d[d$state == "H3K27me3 only" & d$CPM >= HIGH_CPM, ], category = sprintf("H3K27me3 only, CPM >= %g", HIGH_CPM)))
}))
disc <- disc[, c("cell_type", "category", "gene", "CPM", "K4_signal", "K27_signal")]
disc$gene_id <- unname(label2id[disc$gene]); disc <- disc[, c(1:3, ncol(disc), 4:(ncol(disc) - 1))]
disc$K4_signal <- round(disc$K4_signal, 2); disc$K27_signal <- round(disc$K27_signal, 2)
nc <- disc$cell_type == "ncPericyte"
for (r in colnames(ncpc_reps)) { disc[[paste0("CPM_", r)]] <- NA; disc[nc, paste0("CPM_", r)] <- round(ncpc_reps[disc$gene[nc], r], 2) }
disc <- disc[order(disc$cell_type, disc$category, -disc$CPM), ]
write.table(disc, file.path(outdir, "discordant_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
dcount <- as.data.frame.matrix(table(disc$cell_type, disc$category))
write.table(cbind(cell_type = rownames(dcount), dcount), file.path(outdir, "discordant_genes_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(dcount)

# ---- 4. HOX and lineage genes ------------------------------------------------------------------------
hox <- sort(grep("^HOX[ABCD][0-9]+$", genes, value = TRUE))
hox <- hox[order(substr(hox, 4, 4), as.integer(sub("^HOX[ABCD]", "", hox)))]
lineage <- c("TBXT", "MIXL1", "HAND1", "FOXF1", "MEOX1", "TBX6", "SOX10", "PAX3", "TFAP2A", "FOXD3",
             "PDGFRB", "CSPG4", "RGS5", "MCAM", "ACTA2", "TAGLN", "NOTCH3")
panel <- c(hox, intersect(lineage, genes))
pt <- wide[match(panel, wide$gene), c("gene", grep("^(state|CPM)_", colnames(wide), value = TRUE))]
for (r in colnames(ncpc_reps)) pt[[paste0("CPM_", r)]] <- round(ncpc_reps[panel, r], 2)
write.table(pt, file.path(outdir, "HOX_lineage_state_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# heatmap: expression (log2 CPM) with promoter state as text code
hm <- expr[panel, ]
code <- sapply(names(CELL_TYPES), function(ct) c("H3K4me3 only" = "K4", "Bivalent" = "Bv", "H3K27me3 only" = "K27", "Unmarked" = "")[
  as.character(state_of(k4[panel, ct], k27[panel, ct]))])
hm_reps <- lcpm[panel, c(grep("^Mesoderm_", colnames(lcpm)), grep("^mesPC_", colnames(lcpm)), grep("^ncPC_", colnames(lcpm)))]
ann_r <- data.frame(set = ifelse(panel %in% hox, sub("^(HOX[ABCD]).*", "\\1", panel), "lineage"), row.names = panel)
png(file.path(outdir, "Fig4_HOX_lineage_state_expression.png"), width = 1500, height = 2700, res = 200)
pheatmap(hm, cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = code, number_color = "black", fontsize_number = 7,
         color = colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(50), annotation_row = ann_r, fontsize = 7,
         gaps_row = cumsum(table(factor(ann_r$set, levels = unique(ann_r$set)))), border_color = "white", cellwidth = 40,
         main = "HOX / lineage genes: mean log2 CPM (colour)\npromoter state (text): K4 = H3K4me3 only, Bv = bivalent, K27 = H3K27me3 only")
dev.off()
png(file.path(outdir, "Fig4b_HOX_lineage_expression_replicates.png"), width = 1900, height = 2700, res = 200)
pheatmap(hm_reps, cluster_rows = FALSE, cluster_cols = FALSE, color = colorRampPalette(c("#f7fbff", "#6baed6", "#08306b"))(50),
         annotation_row = ann_r, gaps_row = cumsum(table(factor(ann_r$set, levels = unique(ann_r$set)))), gaps_col = c(4, 8),
         fontsize = 7, border_color = "white", main = "HOX / lineage genes: log2 CPM per replicate (WT)")
dev.off()

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done. Outputs in", outdir, "\n")
