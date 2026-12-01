#!/usr/bin/env Rscript
# =============================================================================
# 04_integration.R  -  link promoter chromatin changes (CUT&RUN) to expression changes (RNA-seq)
#
# Comparisons (chromatin and RNA always compared within the same pair):
#   ncPericyte vs mesPericyte  (between pericyte origins)   RNA: DE_ncPC_vs_mesPC.tsv
#   Mesoderm   vs mesPericyte  (development)                RNA: DE_Mesoderm_vs_mesPC.tsv
#   NeuralCrest -> ncPericyte is added once the new NeuralCrest CUT&RUN data are in.
#
# Part A - CUT&RUN promoter signal comparison on MANE promoters (replaces the earlier promoter sheets
#   of Signal_comparison_pericytes.xlsx, which used gene-start promoters and counts without -O).
#   Same method as before (MAnorm-like): on promoters with a peak/domain in either cell type,
#   M = log2(a+1) - log2(b+1), A = mean log2; a line M ~ A fitted on promoters with a peak in both
#   (robust, outliers > 3 MAD dropped) is subtracted; exact binomial test on the normalised split of
#   the reads; BH FDR. Call 'higher_in_X' if |log2FC_norm| >= 1, FDR < 0.05 and >= 2x over IgG in X.
#   CUT&RUN has one sample per cell type, so this is a descriptive test of read counts, not of
#   biological replicates.
#
# Part B - integration. Every RNA-tested gene with a MANE promoter gets its promoter state in both
#   cell types (H3K4me3 only / bivalent / H3K27me3 only / unmarked) and the change in each mark.
#   Each DE gene (FDR < 0.05, |log2FC| >= 1, from 03_de_edger.R) is put in ONE category:
#     Bivalent             bivalent in either cell type; sub-labelled by the state transition
#                          (e.g. "Bivalent -> H3K4me3 only"), kept separate as requested; the
#                          column chromatin_agreement still says whether its marks agree with the RNA
#     Chromatin-supported  the promoter change agrees with the RNA change: for a gene higher in X,
#                          H3K4me3 higher in X and/or H3K27me3 higher in the other cell type
#                          (signal call), or a gain/loss of the peak/domain in that direction
#     Opposite             promoter change in the opposite direction to the RNA change
#     Mixed                evidence in both directions (e.g. H3K4me3 agrees, H3K27me3 disagrees)
#     No promoter change   no H3K4me3/H3K27me3 change at the promoter (regulated elsewhere,
#                          e.g. enhancers, or below what one CUT&RUN sample can detect)
#   Ranking within a category: score = |RNA log2FC| + |H3K4me3 log2FC| + |H3K27me3 log2FC| over the
#   concordant changes only (all on log2 scale), ties broken by RNA FDR.
#   Enrichment: over-representation (fgsea::fora) of each category x direction, MSigDB 7.5.1 Hallmark,
#   GO BP, Reactome; universe = RNA-tested genes with a MANE promoter.
#
# Usage:
#   Rscript 04_integration.R <DE_dir> <overlap_dir> <signal_dir> <outdir>
#   (overlap_dir has beds/promoters_mane.bed, H3K4me3_genes_matrix_mane.tsv, H3K27me3_genes_matrix_mane.tsv;
#    signal_dir has counts_promoters_mane_O.txt and library_sizes.tsv)
# =============================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(pheatmap); library(fgsea); library(msigdbr); library(data.table)
})
set.seed(42)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 04_integration.R <DE_dir> <overlap_dir> <signal_dir> <outdir>")
de_dir <- args[1]; overlap_dir <- args[2]; signal_dir <- args[3]; outdir <- args[4]
for (d in c("promoter_signal", "categories", "enrichment")) dir.create(file.path(outdir, d), recursive = TRUE, showWarnings = FALSE)

# from/to only set how bivalent 'transitions' are written: development reads Mesoderm -> mesPericyte
COMPS <- list(ncPericyte_vs_mesPericyte = list(a = "ncPericyte", b = "mesPericyte", de = "DE_ncPC_vs_mesPC.tsv", from = "mesPericyte", to = "ncPericyte"),
              Mesoderm_vs_mesPericyte   = list(a = "Mesoderm",   b = "mesPericyte", de = "DE_Mesoderm_vs_mesPC.tsv", from = "Mesoderm", to = "mesPericyte"))
MARKS <- c("H3K4me3", "H3K27me3")
FC_CUT <- 1; FDR_CUT <- 0.05; IGG_CUT <- 1
CAT_LEVELS <- c("Chromatin-supported", "Bivalent", "Opposite", "No promoter change")
CAT_COLS <- c("Chromatin-supported" = "#1b7837", "Bivalent" = "#9970ab", "Opposite" = "#d6604d", "No promoter change" = "#bdbdbd")

# ---- inputs -------------------------------------------------------------------------------------------
prom <- read.delim(file.path(overlap_dir, "beds", "promoters_mane.bed"), header = FALSE,
                   col.names = c("chr", "start", "end", "gene_id", "gene_name", "strand", "tss_source"))
calls <- lapply(setNames(MARKS, MARKS), function(mk) {
  x <- read.delim(file.path(overlap_dir, paste0(mk, "_genes_matrix_mane.tsv")), check.names = FALSE)
  x[match(prom$gene_id, x$gene_id), ] })
lines <- readLines(file.path(signal_dir, "counts_promoters_mane_O.txt"))
cnt <- read.delim(text = lines[grep("^Geneid", lines):length(lines)], check.names = FALSE)
colnames(cnt) <- sub("\\.sorted.*$", "", basename(colnames(cnt)))
cnt <- cnt[match(prom$gene_id, cnt$Geneid), ]
for (j in 7:ncol(cnt)) cnt[[j]] <- as.numeric(cnt[[j]])   # avoid integer overflow in count x library-size products
libs <- read.delim(file.path(signal_dir, "library_sizes.tsv")); lib <- setNames(as.numeric(libs$total_reads), libs$sample)
sn <- function(ct, mk) paste0(ct, "ptWTC11pt", mk)
state_of <- function(ct) {
  k4 <- calls$H3K4me3[[ct]]; k27 <- calls$H3K27me3[[ct]]
  ifelse(k4 == 1 & k27 == 1, "Bivalent", ifelse(k4 == 1, "H3K4me3 only", ifelse(k27 == 1, "H3K27me3 only", "Unmarked"))) }

gene_sets <- lapply(list(Hallmark = c("H", NA), GO_BP = c("C5", "GO:BP"), Reactome = c("C2", "CP:REACTOME")), function(d) {
  x <- if (is.na(d[2])) msigdbr(species = "Homo sapiens", category = d[1]) else msigdbr(species = "Homo sapiens", category = d[1], subcategory = d[2])
  split(x$ensembl_gene, x$gs_name) })

# ---- Part A: promoter signal comparison (MAnorm-like) ---------------------------------------------------
robust_fit <- function(x, y) {
  f <- coef(lm(y ~ x))
  for (i in 1:3) { r <- y - (f[1] + f[2] * x); mad <- median(abs(r - median(r))) * 1.4826
    k <- abs(r) < 3 * mad; f <- coef(lm(y[k] ~ x[k])) }
  unname(f) }
compare_promoters <- function(a, b, mk) {
  x <- cnt[[sn(a, mk)]]; y <- cnt[[sn(b, mk)]]
  inA <- calls[[mk]][[a]] == 1; inB <- calls[[mk]][[b]] == 1
  peak <- ifelse(inA & inB, "both", ifelse(inA, paste0(a, "_only"), ifelse(inB, paste0(b, "_only"), "neither")))
  M <- log2(x + 1) - log2(y + 1); A <- 0.5 * (log2(x + 1) + log2(y + 1))
  com <- peak == "both" & (x + y) >= 10
  f <- robust_fit(A[com], M[com]); Mn <- M - (f[1] + f[2] * A)
  tot <- x + y; xn <- round(tot * 2^Mn / (1 + 2^Mn)); lo <- pmin(xn, tot - xn)
  p <- ifelse(tot == 0, 1, pmin(1, 2 * pbinom(lo, tot, 0.5)))
  tested <- inA | inB
  q <- rep(NA_real_, length(p)); q[tested] <- p.adjust(p[tested], "BH")
  ea <- log2((x + 1) / (cnt[[sn(a, "IgG")]] * lib[sn(a, mk)] / lib[sn(a, "IgG")] + 1))
  eb <- log2((y + 1) / (cnt[[sn(b, "IgG")]] * lib[sn(b, mk)] / lib[sn(b, "IgG")] + 1))
  call <- ifelse(!tested, "not_tested",
          ifelse(Mn >= FC_CUT & q < FDR_CUT & ea >= IGG_CUT, paste0("higher_in_", a),
          ifelse(Mn <= -FC_CUT & q < FDR_CUT & eb >= IGG_CUT, paste0("higher_in_", b), "not_different")))
  data.frame(gene_id = prom$gene_id, gene_name = prom$gene_name, peak_call = peak,
             reads_a = x, reads_b = y, IgG_a = cnt[[sn(a, "IgG")]], IgG_b = cnt[[sn(b, "IgG")]],
             log2FC_norm = round(Mn, 3), mean_log2_signal = round(A, 3), pvalue = signif(p, 4), padj_BH = signif(q, 4),
             log2_enrich_over_IgG_a = round(ea, 2), log2_enrich_over_IgG_b = round(eb, 2), signal_call = call,
             fit_slope = round(f[2], 4), fit_intercept = round(f[1], 4), n_fit = sum(com))
}

sig <- list(); fit_rows <- list()
for (cn in names(COMPS)) { a <- COMPS[[cn]]$a; b <- COMPS[[cn]]$b
  for (mk in MARKS) {
    t <- compare_promoters(a, b, mk); sig[[cn]][[mk]] <- t
    out <- t[t$signal_call != "not_tested", ]
    names(out) <- sub("_a$", paste0("_", a), sub("_b$", paste0("_", b), names(out)))
    out <- out[order(out$padj_BH, -abs(out$log2FC_norm)), setdiff(names(out), c("fit_slope", "fit_intercept", "n_fit"))]
    fwrite(out, file.path(outdir, "promoter_signal", sprintf("promoter_signal_%s_%s.tsv", cn, mk)), sep = "\t")
    fit_rows[[paste(cn, mk)]] <- data.frame(comparison = cn, mark = mk, promoters_tested = nrow(out),
      higher_in_first = sum(out$signal_call == paste0("higher_in_", a)), higher_in_second = sum(out$signal_call == paste0("higher_in_", b)),
      fit_slope = t$fit_slope[1], fit_intercept = t$fit_intercept[1], promoters_in_fit = t$n_fit[1])
    g <- ggplot(out, aes(mean_log2_signal, log2FC_norm, colour = signal_call)) + geom_point(size = 0.5, alpha = 0.6) +
      geom_hline(yintercept = c(-FC_CUT, 0, FC_CUT), linetype = c(2, 1, 2), colour = "grey40") +
      scale_colour_manual(values = setNames(c("#b2182b", "#2166ac", "grey70"), c(paste0("higher_in_", a), paste0("higher_in_", b), "not_different"))) +
      theme_bw(base_size = 9) + labs(x = "mean log2 reads (A)", y = sprintf("normalised log2 FC, %s / %s (M)", a, b), colour = NULL,
      title = sprintf("%s promoter signal: %s vs %s (MANE promoters)", mk, a, b),
      subtitle = sprintf("%d promoters with a peak in either; %d higher in %s, %d higher in %s", nrow(out),
                         fit_rows[[paste(cn, mk)]]$higher_in_first, a, fit_rows[[paste(cn, mk)]]$higher_in_second, b))
    ggsave(file.path(outdir, "promoter_signal", sprintf("MA_%s_%s.png", cn, mk)), g, width = 6.5, height = 4.8, dpi = 200)
  } }
fit_tab <- do.call(rbind, fit_rows); fwrite(fit_tab, file.path(outdir, "promoter_signal", "promoter_signal_summary.tsv"), sep = "\t")
print(fit_tab, row.names = FALSE)

# HOX promoter signal (replaces the earlier FigS4)
hox_ids <- prom$gene_id[grepl("^HOX[ABCD][0-9]+$", prom$gene_name)]
hx <- rbindlist(lapply(names(COMPS), function(cn) rbindlist(lapply(MARKS, function(mk) {
  t <- sig[[cn]][[mk]]; t <- t[t$gene_id %in% hox_ids, ]
  data.table(comparison = cn, mark = mk, gene = t$gene_name, log2FC = ifelse(t$signal_call == "not_tested", NA, t$log2FC_norm),
             significant = grepl("^higher", t$signal_call), tested = t$signal_call != "not_tested") }))))
hx[, cluster := substr(gene, 1, 4)][, num := as.integer(sub("^HOX[ABCD]", "", gene))]
hx[, gene := factor(gene, levels = unique(gene[order(cluster, num)]))]
hx[, comparison := factor(comparison, levels = names(COMPS))]
g <- ggplot(hx, aes(gene, interaction(mark, comparison, sep = "\n"), fill = log2FC)) + geom_tile(colour = "white") +
  geom_point(data = hx[significant == TRUE], size = 0.9) + geom_text(data = hx[tested == FALSE], label = "-", colour = "grey40", size = 3) +
  facet_grid(. ~ cluster, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-6, 6), oob = scales::squish, na.value = "grey92") +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(x = NULL, y = NULL, fill = "normalised\nlog2 FC\n(first / mesPC)",
       title = "HOX promoters (MANE): normalised CUT&RUN signal difference vs mesPericyte",
       subtitle = "dot = significant (|log2FC| >= 1, FDR < 0.05, >= 2x over IgG); grey with '-' = no peak in either cell type")
ggsave(file.path(outdir, "promoter_signal", "HOX_promoter_signal.png"), g, width = 11, height = 3.6, dpi = 200)
fwrite(hx[, .(comparison, mark, gene, log2FC, significant, tested)], file.path(outdir, "promoter_signal", "HOX_promoter_signal.tsv"), sep = "\t")

# ---- Part B: integration -------------------------------------------------------------------------------------
cat_rows <- list(); trans_rows <- list()
for (cn in names(COMPS)) {
  a <- COMPS[[cn]]$a; b <- COMPS[[cn]]$b
  de <- read.delim(file.path(de_dir, COMPS[[cn]]$de))
  de <- de[de$gene_id %in% prom$gene_id, ]
  i <- match(de$gene_id, prom$gene_id)
  k4 <- sig[[cn]]$H3K4me3[i, ]; k27 <- sig[[cn]]$H3K27me3[i, ]
  st_a <- state_of(a)[i]; st_b <- state_of(b)[i]
  fr <- COMPS[[cn]]$from; to <- COMPS[[cn]]$to; trans <- paste(state_of(fr)[i], "->", state_of(to)[i])
  up <- de$log2FC > 0                     # RNA higher in a
  hiA <- function(t) t$signal_call == paste0("higher_in_", a); hiB <- function(t) t$signal_call == paste0("higher_in_", b)
  pres <- function(mk, ct) calls[[mk]][[ct]][i] == 1
  # concordant / opposite evidence, per mark (signal call OR presence gain/loss)
  k4_with  <- ifelse(up, hiA(k4)  | (pres("H3K4me3", a) & !pres("H3K4me3", b)),  hiB(k4)  | (pres("H3K4me3", b) & !pres("H3K4me3", a)))
  k27_with <- ifelse(up, hiB(k27) | (pres("H3K27me3", b) & !pres("H3K27me3", a)), hiA(k27) | (pres("H3K27me3", a) & !pres("H3K27me3", b)))
  k4_against  <- ifelse(up, hiB(k4)  | (pres("H3K4me3", b) & !pres("H3K4me3", a)),  hiA(k4)  | (pres("H3K4me3", a) & !pres("H3K4me3", b)))
  k27_against <- ifelse(up, hiA(k27) | (pres("H3K27me3", a) & !pres("H3K27me3", b)), hiB(k27) | (pres("H3K27me3", b) & !pres("H3K27me3", a)))
  biv <- st_a == "Bivalent" | st_b == "Bivalent"
  # agreement between promoter change and RNA change, for every gene (bivalent ones included)
  agreement <- ifelse((k4_with | k27_with) & (k4_against | k27_against), "Mixed",
               ifelse(k4_with | k27_with, "Supported", ifelse(k4_against | k27_against, "Opposite", "No change")))
  category <- ifelse(biv, "Bivalent", c(Supported = "Chromatin-supported", Opposite = "Opposite", Mixed = "Mixed",
                                         `No change` = "No promoter change")[agreement])
  evidence <- trimws(paste(ifelse(k4_with, "H3K4me3", ""), ifelse(k27_with, "H3K27me3", "")))
  score <- abs(de$log2FC) + ifelse(k4_with, abs(k4$log2FC_norm), 0) + ifelse(k27_with, abs(k27$log2FC_norm), 0)
  tab <- data.frame(gene_id = de$gene_id, gene_name = de$gene_name,
    RNA_direction = ifelse(de$DE == "ns", "ns", ifelse(up, paste("higher in", a), paste("higher in", b))),
    RNA_log2FC = de$log2FC, RNA_FDR = de$FDR, RNA_DE = de$DE, loo_support = de$loo_support,
    category = ifelse(de$DE == "ns", NA, category), chromatin_agreement = agreement, transition = trans,
    state_a = st_a, state_b = st_b, concordant_marks = ifelse(evidence == "", NA, gsub(" ", "+", evidence)),
    H3K4me3_log2FC = k4$log2FC_norm, H3K4me3_FDR = k4$padj_BH, H3K4me3_call = k4$signal_call,
    H3K27me3_log2FC = k27$log2FC_norm, H3K27me3_FDR = k27$padj_BH, H3K27me3_call = k27$signal_call,
    score = round(score, 3), de[, grep("^meanCPM_", names(de))], check.names = FALSE)
  names(tab) <- sub("^state_a$", paste0("state_", a), sub("^state_b$", paste0("state_", b), names(tab)))
  tcol <- sprintf("transition_%s_to_%s", fr, to); names(tab)[names(tab) == "transition"] <- tcol
  tab <- tab[order(is.na(tab$category), tab$category, -tab$score, tab$RNA_FDR), ]
  fwrite(tab, file.path(outdir, sprintf("integration_%s_all_genes.tsv", cn)), sep = "\t", na = "")
  degs <- tab[!is.na(tab$category), ]
  for (ct in unique(degs$category)) for (dir in unique(degs$RNA_direction)) {
    s <- degs[degs$category == ct & degs$RNA_direction == dir, ]
    if (nrow(s)) fwrite(s, file.path(outdir, "categories", sprintf("%s__%s__%s.tsv", cn, gsub(" ", "_", ct), gsub(" ", "_", dir))), sep = "\t", na = "")
  }
  cc <- as.data.frame(table(category = degs$category, RNA_direction = degs$RNA_direction)); cc$comparison <- cn
  cat_rows[[cn]] <- cc[, c("comparison", "RNA_direction", "category", "Freq")]
  bv <- degs[degs$category == "Bivalent", ]
  if (nrow(bv)) { tr <- as.data.frame(table(transition = bv[[tcol]], RNA_direction = bv$RNA_direction,
                                             chromatin_agreement = bv$chromatin_agreement))
    tr <- tr[tr$Freq > 0, ]; tr$comparison <- cn; tr$transition_from_to <- paste(fr, "->", to)
    trans_rows[[cn]] <- tr[order(tr$RNA_direction, -tr$Freq), c("comparison", "transition_from_to", "RNA_direction", "transition", "chromatin_agreement", "Freq")] }

  # figures: category bars and RNA vs chromatin scatter
  degs$category <- factor(degs$category, levels = c(CAT_LEVELS, "Mixed"))
  g <- ggplot(degs, aes(RNA_direction, fill = category)) + geom_bar() +
    scale_fill_manual(values = c(CAT_COLS, Mixed = "#fdb863"), drop = FALSE) + theme_bw(base_size = 10) +
    labs(x = NULL, y = "DE genes (FDR < 0.05, |log2FC| >= 1, MANE promoter)", fill = NULL,
         title = sprintf("%s vs %s: promoter chromatin behind the expression changes", a, b))
  ggsave(file.path(outdir, sprintf("Fig_categories_%s.png", cn)), g, width = 6.5, height = 5, dpi = 200)
  sc <- rbind(data.frame(mark = "H3K4me3", RNA = degs$RNA_log2FC, chrom = degs$H3K4me3_log2FC, category = degs$category, gene = degs$gene_name),
              data.frame(mark = "H3K27me3", RNA = degs$RNA_log2FC, chrom = degs$H3K27me3_log2FC, category = degs$category, gene = degs$gene_name))
  sc <- sc[!is.na(sc$chrom), ]
  rho <- sapply(c("H3K4me3", "H3K27me3"), function(mk) with(sc[sc$mark == mk, ], cor(RNA, chrom, method = "spearman")))
  lab <- do.call(rbind, lapply(split(sc, sc$mark), function(d) { d <- d[d$category == "Chromatin-supported", ]
    d[order(-abs(d$RNA) - abs(d$chrom)), ][1:min(12, nrow(d)), ] }))
  g <- ggplot(sc, aes(chrom, RNA, colour = category)) + geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 0.7, alpha = 0.6) + geom_text_repel(data = lab, aes(label = gene), size = 2.3, colour = "black", max.overlaps = 30) +
    facet_wrap(~mark, labeller = labeller(mark = function(m) sprintf("%s (rho = %.2f)", m, rho[m]))) +
    scale_colour_manual(values = c(CAT_COLS, Mixed = "#fdb863")) + theme_bw(base_size = 9) +
    labs(x = sprintf("promoter signal, normalised log2 FC (%s / %s)", a, b), y = sprintf("RNA log2 FC (%s / %s)", a, b), colour = NULL,
         title = sprintf("%s vs %s: DE genes, promoter signal change vs expression change", a, b),
         subtitle = "DE genes with a peak/domain at the promoter in either cell type")
  ggsave(file.path(outdir, sprintf("Fig_RNA_vs_chromatin_%s.png", cn)), g, width = 10, height = 4.8, dpi = 200)
  cat(sprintf("%s: rho(RNA, H3K4me3) = %.2f, rho(RNA, H3K27me3) = %.2f among DE genes\n", cn, rho[1], rho[2]))

  # enrichment per category x direction (ORA), universe = RNA-tested genes with a MANE promoter
  universe <- tab$gene_id
  ora <- rbindlist(lapply(names(gene_sets), function(coll) {
    gsl <- lapply(gene_sets[[coll]], function(s) intersect(unique(s), universe)); gsl <- gsl[lengths(gsl) >= 10 & lengths(gsl) <= 500]
    rbindlist(lapply(split(degs$gene_id, paste(degs$category, degs$RNA_direction, sep = " | ")), function(hits) {
      if (length(hits) < 10) return(NULL)
      r <- fora(gsl, hits, universe, minSize = 10, maxSize = 500); r$collection <- coll; r }), idcol = "list") }), fill = TRUE)
  if (nrow(ora)) {
    ora$overlapGenes <- sapply(ora$overlapGenes, function(o) paste(head(prom$gene_name[match(o, prom$gene_id)], 30), collapse = ","))
    ora <- ora[order(ora$list, ora$padj)]
    fwrite(ora, file.path(outdir, "enrichment", sprintf("ORA_%s.tsv", cn)), sep = "\t")
    top <- ora[padj < 0.05, head(.SD[order(padj)], 6), by = list]
    if (nrow(top)) {
      top$name <- substr(gsub("_", " ", sub("^(HALLMARK|GOBP|REACTOME)_", "", top$pathway)), 1, 55)
      top$name <- factor(top$name, levels = rev(unique(top$name)))
      g <- ggplot(top, aes(list, name, size = overlap, colour = -log10(padj))) + geom_point() +
        scale_colour_viridis_c(option = "C", end = 0.9) + theme_bw(base_size = 7.5) +
        theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
        labs(x = NULL, y = NULL, size = "genes", title = sprintf("%s vs %s: enriched gene sets per category (top 6, FDR < 0.05)", a, b))
      ggsave(file.path(outdir, "enrichment", sprintf("ORA_%s.png", cn)), g, width = 9, height = 0.17 * length(unique(top$name)) + 2.2, dpi = 200, limitsize = FALSE)
    }
  }
}
cats <- do.call(rbind, cat_rows); fwrite(cats, file.path(outdir, "category_counts.tsv"), sep = "\t"); print(cats, row.names = FALSE)
if (length(trans_rows)) fwrite(do.call(rbind, trans_rows), file.path(outdir, "bivalent_transitions.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
cat("Done. Outputs in", outdir, "\n")
