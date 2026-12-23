# MultiBatch(): batch-adjusted counts from a fitted DESeq2 model, for any design.
#
# Idea. The fitted model predicts what each sample would have looked like in
# every batch, everything else about it unchanged. The adjustment moves each
# sample from the prediction for its own batch to the average of those
# predictions (the midpoint, when there are two batches):
#
#   log2 shift = mean over batches b of  prediction(sample, batch b)
#                - prediction(sample, its own batch)
#   adjusted count = normalized count * 2^shift
#
# With ~ ... + Batch this is eq. 1-2 of the article, and with a Batch:Sex term
# it is eq. 3-6. Because it uses predictions and not coefficient names, it does
# not depend on level names, term order, reference levels or the coding of the
# design, and it accepts any number of batches and of interactions with batch.
#
# Adjusted counts are for plots and exploration. Test on the original dds.
#
# Arguments
#   dds              DESeqDataSet after DESeq() (betaPrior = FALSE, the default).
#   batch_factor     colData column holding the batch. Several columns can be
#                    given, e.g. c("Site", "Run"); all are then removed.
#   interact_factor  optional. Interactions with batch are read from the design;
#                    naming them here only checks that they are really in it.
#   mode             "center": batches meet at their average (equal weights).
#                    "reference": all batches are moved to `reference`.
#   use_normalized   TRUE: adjust counts(dds, normalized = TRUE). FALSE: raw.
#   round_out        TRUE: round to integers.
#   independentFiltering  ignored; kept so that older calls still run.
#   verbose          print what is being removed.
#   model            formula, needed only when the design does not name the batch
#                    (a custom matrix, or a combined factor such as ~ group).
#                    It must describe the same model as the fitted design.
#   reference        batch level used by mode = "reference" (default: first).
#   batch_covariates numeric nuisance columns of the design (e.g. "RIN") to
#                    remove as well, by setting them to their mean.
#   center_over      "shared": average over batches in which every group that
#                    interacts with batch was observed, so that groups stay
#                    comparable. "within": each group uses its own batches; then
#                    differences BETWEEN those groups still contain batch.
#   zero_batches     "exclude": for a gene with no reads in a batch, that batch
#                    is left out of the average (0 cannot be rescaled, and its
#                    fold change is arbitrary). "include": original behaviour,
#                    which can shrink such a gene to about 0 in every batch.
#
# Value: a list with adjusted_counts, log2_shift (gene x sample; add it to
# log2-scale normalized values), delta_tables and scaling_tables (per
# interaction group, gene x batch), gene_flags, support (samples per group and
# batch), variance_inflation, and the settings used.

MultiBatch <- function(dds,
                       batch_factor,
                       interact_factor = NULL,
                       mode = c("center", "reference"),
                       use_normalized = TRUE,
                       round_out = TRUE,
                       independentFiltering = NULL,
                       verbose = TRUE,
                       model = NULL,
                       reference = NULL,
                       batch_covariates = NULL,
                       center_over = c("shared", "within"),
                       zero_batches = c("exclude", "include")) {
  mode <- match.arg(mode)
  center_over <- match.arg(center_over)
  zero_batches <- match.arg(zero_batches)
  fail <- function(...) stop(..., call. = FALSE)
  say <- function(...) if (verbose) message(...)

  ## 1. Inputs -----------------------------------------------------------------
  if (!methods::is(dds, "DESeqDataSet")) fail("dds must be a DESeqDataSet.")
  if (length(DESeq2::resultsNames(dds)) == 0)
    fail("dds has no fitted coefficients. Run DESeq(dds) first.")
  if (isTRUE(attr(dds, "betaPrior")))
    fail("dds was fitted with betaPrior = TRUE. Its shrunken fold changes would ",
         "under-correct the batch effect. Refit with DESeq(dds, betaPrior = FALSE).")

  cd <- as.data.frame(SummarizedExperiment::colData(dds))
  missing_cols <- setdiff(c(batch_factor, interact_factor, batch_covariates), names(cd))
  if (length(missing_cols))
    fail("Not found in colData(dds): ", paste(missing_cols, collapse = ", "), ".")

  if (is.null(model)) {
    model <- DESeq2::design(dds)
    if (!inherits(model, "formula"))
      fail("The design is a matrix. Give the equivalent formula in `model`, ",
           "e.g. model = ~ Sex * ", batch_factor[1], ".")
  }
  absent <- setdiff(c(batch_factor, batch_covariates), all.vars(model))
  if (length(absent))
    fail(paste(absent, collapse = ", "), " is not in the model ",
         paste(deparse(model), collapse = ""), ", so its effect was not estimated. ",
         "Add it to the design and rerun DESeq(). If a combined factor already ",
         "contains it, describe the same model in `model`.")
  not_numeric <- batch_covariates[!vapply(cd[batch_covariates], is.numeric, logical(1))]
  if (length(not_numeric))
    fail("batch_covariates must be numeric: ", paste(not_numeric, collapse = ", "), ".")

  numeric_batch <- batch_factor[vapply(cd[batch_factor], is.numeric, logical(1))]
  for (v in batch_factor) cd[[v]] <- as.factor(cd[[v]])
  for (v in names(cd)) {
    if (is.character(cd[[v]])) cd[[v]] <- factor(cd[[v]])
    if (is.factor(cd[[v]])) cd[[v]] <- droplevels(cd[[v]])
  }

  # Batches are the observed combinations of the batch column(s).
  batch <- droplevels(interaction(cd[batch_factor], sep = ":", lex.order = TRUE))
  batches <- levels(batch)
  if (length(batches) < 2) fail("The batch factor needs at least 2 levels.")
  if (is.null(reference)) reference <- batches[1]
  if (!reference %in% batches)
    fail("reference '", reference, "' is not a batch. Batches: ",
         paste(batches, collapse = ", "), ".")

  ## 2. Does the formula describe the model that was fitted? --------------------
  X <- attr(dds, "modelMatrix")
  if (is.null(X)) X <- stats::model.matrix(model, cd)
  if (nrow(X) != ncol(dds))
    fail("dds was subset after DESeq(). Run MultiBatch() on the complete fitted ",
         "object, then subset the adjusted counts.")

  mf <- stats::model.frame(model, cd, na.action = stats::na.fail)
  tt <- stats::terms(mf)
  M <- stats::model.matrix(tt, mf)
  # scale columns so that rank decisions do not depend on units
  unit <- pmax(apply(abs(M), 2, max), .Machine$double.eps)
  M_scaled <- sweep(M, 2, unit, "/")
  X_scaled <- sweep(X, 2, pmax(apply(abs(X), 2, max), .Machine$double.eps), "/")
  rank_of <- function(A) if (ncol(A)) qr(A, tol = 1e-7)$rank else 0L
  r <- rank_of(M_scaled)
  if (rank_of(X_scaled) != r || rank_of(cbind(M_scaled, X_scaled)) != r)
    fail("The fitted model does not match the formula and the current colData. ",
         if (length(numeric_batch))
           paste0(paste(numeric_batch, collapse = ", "), " is numeric, so DESeq2 ",
                  "fitted a slope and not one effect per batch: convert it with ",
                  "factor() and rerun DESeq().")
         else paste0("colData or the design changed after DESeq(), or `model` is ",
                     "not equivalent to the design. Rerun DESeq()."))

  ## 3. Which variables interact with batch? ------------------------------------
  term_factors <- attr(tt, "factors")
  term_vars <- lapply(seq_len(ncol(term_factors)), function(k) {
    rows <- rownames(term_factors)[term_factors[, k] > 0]
    unique(unlist(lapply(rows, function(z) all.vars(str2lang(z)))))
  })
  with_batch <- Filter(function(v) any(batch_factor %in% v), term_vars)
  interacting <- setdiff(unique(unlist(with_batch)), c(batch_factor, batch_covariates))
  not_in_model <- setdiff(interact_factor, interacting)
  if (length(not_in_model))
    fail("The model has no interaction between batch and ",
         paste(not_in_model, collapse = ", "), ". Add ", batch_factor[1], ":",
         not_in_model[1], " to the design and rerun DESeq(), or leave ",
         "interact_factor out.")
  say("Removing: ", paste(batch_factor, collapse = " + "), " (",
      paste(batches, collapse = ", "), ")",
      if (length(interacting))
        paste0(", estimated separately by ", paste(interacting, collapse = ", ")),
      if (length(batch_covariates))
        paste0("; covariates ", paste(batch_covariates, collapse = ", ")))
  if (length(setdiff(interacting, interact_factor)) && !is.null(interact_factor))
    say("Also in the design, and therefore also used: ",
        paste(setdiff(interacting, interact_factor), collapse = ", "))

  int_factors <- interacting[!vapply(cd[interacting], is.numeric, logical(1))]
  group <- if (length(int_factors))
    droplevels(interaction(cd[int_factors], sep = ":", lex.order = TRUE))
  else factor(rep("(no-int)", nrow(cd)))
  support <- table(group = group, batch = batch)

  ## 4. Predict every sample in every batch -------------------------------------
  sv <- svd(M_scaled)
  keep <- sv$d > max(sv$d) * 1e-7
  M_pinv <- sv$v[, keep, drop = FALSE] %*%
    (t(sv$u[, keep, drop = FALSE]) / sv$d[keep])

  row_space <- tcrossprod(sv$v[, keep, drop = FALSE])
  xlev <- stats::.getXlevels(tt, mf)
  # P[[b]] turns the fitted values of all samples into predictions for batch b
  P <- list()
  estimable <- matrix(FALSE, nrow(cd), length(batches), dimnames = list(NULL, batches))
  for (b in batches) {
    cd_b <- cd
    donor <- which(batch == b)[1]
    for (v in batch_factor) cd_b[[v]][] <- cd[[v]][donor]
    for (v in batch_covariates) cd_b[[v]] <- mean(cd[[v]])
    M_b <- stats::model.matrix(tt, stats::model.frame(tt, cd_b, xlev = xlev),
                               contrasts.arg = attr(M, "contrasts"))
    M_b <- sweep(M_b, 2, unit, "/")
    estimable[, b] <- rowSums(abs(M_b %*% row_space - M_b) > 1e-6) == 0
    P[[b]] <- M_b %*% M_pinv
  }

  own <- cbind(seq_len(nrow(cd)), as.integer(batch))
  if (!all(estimable[own]))
    fail("Batch cannot be separated from ",
         if (length(batch_covariates)) "the batch covariates or " else "",
         "the other terms of the design.")
  lonely <- rowSums(estimable) < 2
  if (any(lonely))
    fail("The effect of batch is confounded with the design: it cannot be ",
         "estimated for ", paste(unique(as.character(group[lonely])), collapse = ", "),
         ". No method can separate the two with these samples.")

  shared <- colSums(!estimable) == 0
  usable <- estimable
  if (mode == "reference") {
    if (!shared[[reference]])
      fail("Not every group can be predicted in batch '", reference, "'. ",
           "Choose another reference",
           if (any(shared)) paste0(": ", paste(batches[shared], collapse = ", ")), ".")
  } else if (center_over == "shared") {
    if (!any(shared))
      fail("No batch contains all the groups of ", paste(interacting, collapse = ", "),
           ", so differences between these groups cannot be freed of batch. ",
           "Use an additive batch term, or center_over = \"within\" to align ",
           "batches inside each group only.")
    usable[, !shared] <- FALSE
    if (!all(shared))
      say("Batches meet at the average of ", paste(batches[shared], collapse = ", "),
          ", the only ones shared by all groups.")
  } else if (!all(shared)) {
    warning("center_over = \"within\": differences between groups of ",
            paste(interacting, collapse = ", "), " still contain batch effects.",
            call. = FALSE)
  }

  ## 5. Warnings about the design -----------------------------------------------
  # A colData column left out of the model but fixed by batch is removed with it.
  drop_batch <- !vapply(term_vars, function(v) any(batch_factor %in% v), logical(1))
  term_of_col <- attr(M, "assign")
  M_nobatch <- M_scaled[, term_of_col %in% c(0, which(drop_batch)), drop = FALSE]
  aliased <- Filter(function(v) {
    f <- cd[[v]]
    if (!is.factor(f) || anyNA(f) || nlevels(f) < 2 || nlevels(f) == length(f)) return(FALSE)
    D <- stats::model.matrix(~ f)
    rank_of(cbind(M_scaled, D)) == r && rank_of(cbind(M_nobatch, D)) > rank_of(M_nobatch)
  }, setdiff(names(cd), all.vars(model)))
  if (length(aliased))
    warning("Not in the design but confounded with batch: ",
            paste(aliased, collapse = ", "),
            ". If this is biology, the adjustment removes it.", call. = FALSE)

  # Variance of the shift, relative to comparing the batches directly.
  inflation <- NA_real_
  if (!length(batch_covariates) && identical(int_factors, interacting)) {
    w <- usable / rowSums(usable)
    P_target <- Reduce(`+`, lapply(batches, function(b) w[, b] * P[[b]]))
    P_own <- Reduce(`+`, lapply(batches, function(b) (batch == b) * P[[b]]))
    var_model <- rowSums((P_target - P_own)^2)
    n_cell <- unclass(support)[as.integer(group), , drop = FALSE]
    own_w <- 0 * w; own_w[own] <- 1
    var_direct <- rowSums(ifelse(n_cell > 0, (w - own_w)^2 / n_cell, 0))
    ok <- var_direct > 0
    inflation <- max(var_model[ok] / var_direct[ok])
    if (inflation > 5)
      warning("Batch is strongly confounded with other terms of the design: the ",
              "variance of its estimate is ", signif(inflation, 2), " times that of a ",
              "balanced comparison. Adjusted counts may be unreliable.", call. = FALSE)
  }
  if (any(support == 1))
    say("Some batch groups contain a single sample; their correction is noisy: ",
        "\n  ", paste(utils::capture.output(print(support)), collapse = "\n  "))

  ## 6. Shift per gene and sample -----------------------------------------------
  beta <- as.matrix(stats::coef(dds))
  eta <- tcrossprod(beta, X)                       # fitted log2 values
  raw <- DESeq2::counts(dds)
  G <- nrow(eta)
  pred <- lapply(P, function(p) tcrossprod(eta, p)) # gene x sample, per batch

  # Genes without reads in one batch although the same group has reads elsewhere.
  zero_cell <- matrix(FALSE, G, ncol(dds))          # sample sits in such a cell
  weight <- matrix(1, G, length(batches), dimnames = list(rownames(dds), batches))
  if (zero_batches == "exclude") {
    for (g in levels(group)) {
      in_g <- group == g
      expressed <- rowSums(raw[, in_g, drop = FALSE]) > 0
      for (b in batches[support[g, ] > 0]) {
        cell <- in_g & batch == b
        z <- expressed & rowSums(raw[, cell, drop = FALSE]) == 0
        weight[z, b] <- 0
        zero_cell[z, cell] <- TRUE
      }
    }
  }
  zero_gene <- rowSums(weight == 0) > 0

  average <- function(w) {
    total <- tcrossprod(w, usable * 1)
    sum_w <- Reduce(`+`, lapply(batches, function(b)
      (w[, b] %o% (usable[, b] * 1)) * ifelse(is.finite(pred[[b]]), pred[[b]], 0)))
    ifelse(total > 0, sum_w / total, NA_real_)
  }
  target <- average(weight)
  if (mode == "reference") {
    only_ref <- weight
    only_ref[, batches != reference] <- 0
    at_ref <- average(only_ref)
    target <- ifelse(is.na(at_ref), target, at_ref) # reference has no reads
  }
  shift <- target - eta
  shift[!is.finite(shift) | zero_cell] <- 0
  dimnames(shift) <- dimnames(dds)

  counts_in <- as.matrix(DESeq2::counts(dds, normalized = use_normalized))
  out <- counts_in * 2^shift
  if (round_out) {
    out <- round(out)
    if (max(out) <= .Machine$integer.max) storage.mode(out) <- "integer"
  }

  ## 7. Tables ------------------------------------------------------------------
  delta_tables <- scaling_tables <- NULL
  if (identical(int_factors, interacting)) {
    first <- match(levels(group), group)
    table_for <- function(f) stats::setNames(lapply(first, function(j) {
      tab <- vapply(batches, function(b)
        if (estimable[j, b]) f(j, b) else rep(NA_real_, G), numeric(G))
      matrix(tab, G, dimnames = list(rownames(dds), batches))
    }), levels(group))
    delta_tables <- table_for(function(j, b) {
      ref <- if (estimable[j, reference]) reference else batches[estimable[j, ]][1]
      pred[[b]][, j] - pred[[ref]][, j]
    })
    scaling_tables <- table_for(function(j, b) 2^(target[, j] - pred[[b]][, j]))
  }

  conv <- S4Vectors::mcols(dds)$betaConv
  gene_flags <- data.frame(
    zero_batch = zero_gene,
    not_converged = if (is.null(conv)) NA else !is.na(conv) & !conv,
    max_abs_log2_shift = apply(abs(shift), 1, max),
    row.names = rownames(dds))
  if (any(zero_gene))
    say(sum(zero_gene), " gene(s) have no reads in at least one batch and cannot be fully ",
        "corrected. Drop them before PCA or clustering (gene_flags$zero_batch).")

  list(adjusted_counts = out,
       log2_shift = shift,
       delta_tables = delta_tables,
       scaling_tables = scaling_tables,
       gene_flags = gene_flags,
       support = support,
       variance_inflation = inflation,
       batch_levels = batches,
       interact_levels = levels(group),
       interacting = interacting,
       reference = reference,
       mode = mode)
}
