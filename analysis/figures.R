# Draws the figures of the README. Run from the top folder:  Rscript analysis/figures.R
# Needs DESeq2, limma, sva, ggplot2 and patchwork.
suppressPackageStartupMessages(library(DESeq2))
source("R/MultiBatch.R")
source("R/plot_style.R")
source("analysis/_load.R")

fit <- function(design) DESeq(DESeqDataSetFromMatrix(counts, coldata, design), quiet = TRUE)
dds_single <- fit(~ Day + Batch + Genotype + Sex + Sex:Day + Treatment)
dds_double <- fit(~ Day + Batch + Genotype + Sex + Sex:Batch + Sex:Day + Treatment)

no_batch <- ~ Day + Genotype + Sex + Sex:Day + Treatment
keep_terms <- model.matrix(no_batch, coldata)
to_vst <- function(y, design = no_batch)
  assay(vst(DESeqDataSetFromMatrix(y, coldata, design), blind = FALSE))
adjusted <- function(dds) MultiBatch(dds, "Batch", verbose = FALSE)$adjusted_counts

normalized <- round(counts(dds_double, normalized = TRUE))
storage.mode(normalized) <- "integer"
before <- to_vst(normalized)
multibatch_double <- to_vst(adjusted(dds_double))

## PCA of the day 0 samples ---------------------------------------------------
day0 <- coldata$Day == "0"
pca  <- function(x, title) plot_pca(x[, day0], coldata[day0, ], title, limits = c(-14, 14))
save <- function(name, plot) ggsave(file.path("figures", name), plot, width = 11, height = 4.6, dpi = 150,
                                   device = grDevices::png)   # same fonts as the pages

save("multibatch_pca.png", in_a_row(
  pca(before, "Before correction"),
  pca(to_vst(adjusted(dds_single)), "Single correction"),
  pca(multibatch_double, "Double correction")))

## Double correction by three tools, all given a batch effect for each sex -----
b <- ifelse(coldata$Batch == "a", 1, -1)
limma_double <- limma::removeBatchEffect(before, design = keep_terms,
  covariates = cbind(xx = b * (coldata$Sex == "xx"), xy = b * (coldata$Sex == "xy")))
combat_double <- counts
for (s in levels(coldata$Sex)) {
  i <- coldata$Sex == s
  invisible(capture.output(combat_double[, i] <- sva::ComBat_seq(counts[, i],
    batch = droplevels(coldata$Batch[i]),
    covar_mod = model.matrix(~ Day + Genotype + Treatment, droplevels(coldata[i, ])))))
}
storage.mode(combat_double) <- "integer"
save("double_correction_comparison.png", in_a_row(
  pca(multibatch_double, "MultiBatch, double"),
  pca(limma_double, "limma, double"),
  pca(to_vst(combat_double), "ComBat-seq, double")))

## Supplementary Figure S3 of the article, as published (batches relabelled A/B/C
## for limma and ComBat-seq), with the colour of XY B corrected ----------------
abc <- factor(ifelse(coldata$Sex == "xy" & coldata$Batch == "b", "c", as.character(coldata$Batch)))
invisible(capture.output(combat_abc <- sva::ComBat_seq(normalized, batch = abc,
                                                       covar_mod = keep_terms, full_mod = TRUE)))
storage.mode(combat_abc) <- "integer"
s3 <- function(x, title) {
  se <- vst(DESeqDataSetFromMatrix(normalized, coldata, no_batch), blind = FALSE)
  assay(se) <- x
  se$Group <- factor(paste(toupper(se$Sex), toupper(se$Batch)))
  d <- plotPCA(se[, day0], intgroup = c("Group", "Genotype"), returnData = TRUE)
  pct <- round(100 * attr(d, "percentVar"))
  ggplot(d, aes(PC1, PC2, colour = Group, shape = Genotype)) + geom_point(size = 3) +
    scale_colour_manual(values = c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")) +
    coord_fixed(ratio = 27 / 22, xlim = c(-15, 12), ylim = c(-10, 12)) +
    labs(title = title, x = paste0("PC1: ", pct[1], "% variance"),
         y = paste0("PC2: ", pct[2], "% variance")) +
    theme_classic() + theme(plot.title = element_text(size = 12))
}
ggsave("figures/pca_comp.png", width = 12, height = 4, dpi = 96, device = grDevices::png, plot =
  (s3(multibatch_double, "PCA of VSD, day 0 double MultiBatch") |
   s3(limma::removeBatchEffect(before, batch = abc, design = keep_terms),
      "PCA of VSD, day 0, limma double") |
   s3(to_vst(combat_abc), "PCA of VSD, day 0 combat double")) +
  plot_annotation(title = "Double batch correction methods"))
