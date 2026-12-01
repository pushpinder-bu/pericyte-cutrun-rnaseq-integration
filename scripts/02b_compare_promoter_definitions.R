#!/usr/bin/env Rscript
# Compare promoter states between the original promoters (GTF gene start) and MANE promoters.
# Usage: Rscript 02b_compare_promoter_definitions.R <old_outdir> <mane_outdir> <outfile.tsv>
a <- commandArgs(trailingOnly = TRUE)
old <- read.delim(file.path(a[1], "promoter_state_expression_per_gene.tsv"))
new <- read.delim(file.path(a[2], "promoter_state_expression_per_gene.tsv"))
cts <- sub("^state_", "", grep("^state_", colnames(new), value = TRUE))
g <- intersect(old$gene, new$gene)
res <- do.call(rbind, lapply(cts, function(ct) {
  o <- old[match(g, old$gene), paste0("state_", ct)]; n <- new[match(g, new$gene), paste0("state_", ct)]
  t <- as.data.frame(table(old_state = o, mane_state = n)); t$cell_type <- ct; t[t$Freq > 0, c("cell_type", "old_state", "mane_state", "Freq")] }))
names(res)[4] <- "n_genes"
write.table(res, a[3], sep = "\t", quote = FALSE, row.names = FALSE)
for (ct in cts) { r <- res[res$cell_type == ct, ]
  cat(sprintf("%s: %d genes compared, %d (%.1f%%) changed state\n", ct, sum(r$n_genes),
      sum(r$n_genes[r$old_state != r$mane_state]), 100 * sum(r$n_genes[r$old_state != r$mane_state]) / sum(r$n_genes))) }
