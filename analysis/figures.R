# Draws the figures of the README. Run from the top folder:  Rscript analysis/figures.R
# Needs DESeq2, limma, sva, ggplot2 and patchwork.
suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(patchwork)
})
source("R/MultiBatch.R")

coldata <- read.csv("data/coldata.csv", stringsAsFactors = TRUE)
coldata$Day <- factor(coldata$Day)
rownames(coldata) <- coldata$SampleID
counts <- as.matrix(read.csv("data/counts.csv", row.names = 1, check.names = FALSE))
colnames(counts) <- coldata$SampleID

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
pca <- function(x, title) {
  x <- x[, day0]
  top <- order(rowVars(x), decreasing = TRUE)[1:500]
  p <- prcomp(t(x[top, ]))
  # fixed orientation, so that panels can be compared
  s1 <- sign(mean(p$x[coldata$Sex[day0] == "xy", 1]))
  s2 <- sign(mean(p$x[coldata$Genotype[day0] == "c1", 2]))
  pct <- round(100 * p$sdev^2 / sum(p$sdev^2))
  d <- data.frame(coldata[day0, ], PC1 = s1 * p$x[, 1], PC2 = s2 * p$x[, 2])
  d$Group <- factor(paste(toupper(d$Sex), "batch", toupper(d$Batch)),
                    c("XX batch A", "XX batch B", "XY batch A", "XY batch B"))
  ggplot(d, aes(PC1, PC2, colour = Group, shape = Group)) +
    geom_point(size = 2.6, stroke = 1.1) +
    scale_colour_manual(values = c("#C8641B", "#C8641B", "#2F5D8A", "#2F5D8A")) +
    scale_shape_manual(values = c(16, 1, 17, 2)) +
    coord_cartesian(xlim = c(-14, 14), ylim = c(-10.5, 10.5)) +
    labs(title = title, x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
         colour = NULL, shape = NULL) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(size = 12), axis.text = element_text(size = 10),
          legend.text = element_text(size = 11))
}
row_of <- function(...) wrap_plots(..., nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")
save <- function(name, plot) ggsave(file.path("figures", name), plot, width = 9.5, height = 3.9, dpi = 150)

save("multibatch_pca.png", row_of(
  pca(before, "Before correction"),
  pca(to_vst(adjusted(dds_single)), "Single correction"),
  pca(multibatch_double, "Double correction (batch \u00d7 sex)")))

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
save("double_correction_comparison.png", row_of(
  pca(multibatch_double, "MultiBatch"),
  pca(limma_double, "limma, batch within sex"),
  pca(to_vst(combat_double), "ComBat-seq, run per sex")))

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
ggsave("figures/pca_comp.png", width = 12, height = 4, dpi = 96, plot =
  (s3(multibatch_double, "PCA of VSD, day 0 double MultiBatch") |
   s3(limma::removeBatchEffect(before, batch = abc, design = keep_terms),
      "PCA of VSD, day 0, limma double") |
   s3(to_vst(combat_abc), "PCA of VSD, day 0 combat double")) +
  plot_annotation(title = "Double batch correction methods"))
