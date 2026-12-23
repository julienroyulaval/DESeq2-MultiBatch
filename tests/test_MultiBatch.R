# Tests for MultiBatch(). Run from the top folder with:  testthat::test_file("tests/test_MultiBatch.R")
# About 1 minute. Data are simulated here, with known batch effects.
suppressPackageStartupMessages({ library(DESeq2); library(testthat) })
if (!exists("MultiBatch")) source(if (file.exists("R/MultiBatch.R")) "R/MultiBatch.R" else "../R/MultiBatch.R")

set.seed(1)
G <- 300
quiet <- function(x) suppressWarnings(suppressMessages(x))
fit <- function(y, cd, design, ...)
  quiet(DESeq(DESeqDataSetFromMatrix(y, cd, design), ...))
effect <- function(k, sd) matrix(rnorm(G * k, 0, sd), G)
simulate <- function(cd, log2_effects) {
  mu <- 2^(runif(G, 6, 10) + log2_effects)
  y <- matrix(rnbinom(length(mu), mu = mu, size = 20), G)
  dimnames(y) <- list(paste0("g", 1:G), paste0("s", 1:nrow(cd)))
  y
}
grid <- function(...) expand.grid(..., stringsAsFactors = TRUE)[, -1]
centred <- function(x) x - rowMeans(x)
rmse <- function(shift, truth) sqrt(mean(centred(shift - truth)^2))
correct <- function(...) quiet(MultiBatch(..., verbose = FALSE))

# Two sexes, two batches, a batch effect specific to each sex
cd <- grid(rep = 1:4, Sex = c("xx", "xy"), Batch = c("a", "b"))
rownames(cd) <- paste0("s", 1:nrow(cd))
lfc <- effect(2, 1)
sex <- effect(1, 1)
by_sample <- lfc[, as.integer(cd$Sex)]
in_b <- cd$Batch == "b"
y <- simulate(cd, t(t(by_sample) * in_b) + sex %*% (cd$Sex == "xy"))
truth <- t(t(by_sample) * ifelse(in_b, -0.5, 0.5))
dds <- fit(y, cd, ~ Sex * Batch)
base <- correct(dds, "Batch")

test_that("two batches with an interaction follow eq. 3-6 of the article", {
  xx <- results(dds, contrast = c(0, 0, 1, 0))$log2FoldChange
  xy <- results(dds, contrast = c(0, 0, 1, 1))$log2FoldChange
  expected <- counts(dds, normalized = TRUE) *
    2^(ifelse(in_b, -0.5, 0.5)[col(y)] * cbind(xx, xy)[, as.integer(cd$Sex)])
  expect_equal(correct(dds, "Batch", "Sex", round_out = FALSE)$adjusted_counts,
               expected, tolerance = 1e-8, ignore_attr = TRUE)
  expect_true(is.integer(base$adjusted_counts))
  expect_lt(rmse(base$log2_shift, truth), 0.2)
})

test_that("the result does not depend on how the same model is written", {
  same <- function(d, ...) expect_equal(correct(d, "Batch", ...)$log2_shift,
                                        base$log2_shift, tolerance = 1e-3)
  same(fit(y, cd, ~ Batch + Sex + Batch:Sex))
  same(fit(y, cd, ~ 0 + Sex + Sex:Batch))
  same(fit(y, transform(cd, group = factor(paste0(Sex, Batch))), ~ group),
       model = ~ Sex * Batch)
  same(fit(y, cd, model.matrix(~ Sex * Batch, cd)), model = ~ Sex * Batch)
  hyphen <- cd; levels(hyphen$Batch) <- c("run-1", "run 2")
  same(fit(y, hyphen, ~ Sex * Batch))
  same(fit(y, transform(cd, Batch = as.integer(Batch)), ~ Sex * Batch))
  relevelled <- dds; relevelled$Batch <- relevel(relevelled$Batch, "b")
  same(relevelled)
})

test_that("several batches, and several factors interacting with batch", {
  cd3 <- grid(rep = 1:4, Sex = c("xx", "xy"), Geno = c("g1", "g2"),
              Batch = c("a", "b", "c"))
  b <- effect(3, 0.8); bs <- effect(3, 0.8); bg <- effect(3, 0.8)
  k <- as.integer(cd3$Batch)
  part <- function(m, on) t(t(m[, k]) * on)
  total <- function(f) f(b)[, k] + part(f(bs), cd3$Sex == "xy") +
    part(f(bg), cd3$Geno == "g2")
  d <- fit(simulate(cd3, total(identity)), cd3, ~ Sex + Geno + Batch + Batch:Sex + Batch:Geno)
  expect_lt(rmse(correct(d, "Batch")$log2_shift, -total(centred)), 0.2)
})

test_that("two batch factors and a numeric nuisance covariate", {
  cd4 <- grid(rep = 1:4, Trt = c("ctl", "trt"), Site = c("p", "q"), Run = c("r1", "r2"))
  cd4$RIN <- runif(nrow(cd4), 6, 10)
  s <- effect(2, 0.7); r <- effect(2, 0.7); rin <- effect(1, 0.3)
  nuisance <- s[, cd4$Site] + r[, cd4$Run] + rin %*% (cd4$RIN - mean(cd4$RIN))
  truth4 <- -(centred(s)[, cd4$Site] + centred(r)[, cd4$Run] +
                rin %*% (cd4$RIN - mean(cd4$RIN)))
  d <- fit(simulate(cd4, nuisance), cd4, ~ RIN + Site + Run + Trt)
  expect_lt(rmse(correct(d, c("Site", "Run"), batch_covariates = "RIN")$log2_shift,
                 truth4), 0.25)
})

test_that("a group missing from one batch keeps groups comparable", {
  cd5 <- grid(rep = 1:4, Sex = c("xx", "xy"), Batch = c("a", "b", "c"))
  cd5 <- cd5[!(cd5$Sex == "xy" & cd5$Batch == "c"), ]
  e <- list(xx = effect(3, 0.8), xy = effect(3, 0.8))
  at <- function(f) sapply(1:nrow(cd5), function(j)
    f(e[[cd5$Sex[j]]])[, as.integer(cd5$Batch[j])])
  X <- model.matrix(~ Sex * Batch, cd5)
  d <- fit(simulate(cd5, at(identity)), cd5, X[, colSums(X) > 0])
  r <- correct(d, "Batch", model = ~ Sex * Batch)
  expect_lt(rmse(r$log2_shift, at(function(m) rowMeans(m[, 1:2]) - m)), 0.25)
  expect_true(all(is.na(r$delta_tables$xy[, "c"])))
})

test_that("a gene without reads in one batch is not erased in the others", {
  cd6 <- grid(rep = 1:4, Trt = c("ctl", "trt"), Batch = c("a", "b", "c"))
  y6 <- simulate(cd6, effect(3, 0.5)[, cd6$Batch])
  y6[1, cd6$Batch == "a"] <- 0L
  r <- correct(fit(y6, cd6, ~ Trt + Batch), "Batch")
  expect_true(r$gene_flags["g1", "zero_batch"])
  expect_true(all(r$adjusted_counts[1, cd6$Batch == "a"] == 0))
  expect_lt(r$gene_flags["g1", "max_abs_log2_shift"], 2)
})

test_that("reference mode leaves the reference batch unchanged", {
  r <- correct(dds, "Batch", mode = "reference", reference = "b")
  expect_equal(max(abs(r$log2_shift[, in_b])), 0, tolerance = 1e-8)
})

test_that("situations that cannot be corrected stop with a message", {
  expect_error(correct(fit(y, cd, ~ Sex), "Batch"), "not in the model")
  expect_error(correct(fit(y, cd, ~ Sex + Batch), "Batch", "Sex"), "no interaction")
  expect_error(correct(DESeqDataSetFromMatrix(y, cd, ~ Batch), "Batch"), "Run DESeq")
  expect_error(correct(dds[, 1:10], "Batch"), "subset after DESeq")
  shuffled <- dds; shuffled$Batch <- rev(shuffled$Batch)[c(2:16, 1)]
  expect_error(correct(shuffled, "Batch"), "does not match")
  slope <- transform(cd, Batch = rep(1:3, length.out = 16))
  expect_error(correct(fit(y, slope, ~ Sex + Batch), "Batch"), "factor()", fixed = TRUE)
  expect_error(correct(fit(y, cd, ~ Sex + Batch, betaPrior = TRUE), "Batch"), "betaPrior")
  nested <- transform(cd, Batch = factor(rep(c("a", "b", "c", "d"), each = 4)))
  nested$Sex <- factor(rep(c("xx", "xy"), each = 8))
  d <- fit(y, transform(nested, g = Batch), ~ g)
  expect_error(correct(d, "Batch", model = ~ Sex * Batch), "No batch contains all")
})

test_that("biology left out of the design and confounded with batch is reported", {
  hidden <- transform(cd, Trt = factor(ifelse(in_b, "trt", "ctl")))
  d <- fit(y, hidden, ~ Sex + Batch)
  expect_warning(MultiBatch(d, "Batch", verbose = FALSE), "confounded with batch: Trt")
})
