library(nlmixr2utils)

skip_on_cran()

# =============================================================================
# Unit tests for sampling() — no model fitting required
# =============================================================================

test_that("sampling: returns a data frame with the same columns", {
  d <- data.frame(ID = rep(1:6, each = 3), y = rnorm(18), TIME = rep(0:2, 6))
  out <- sampling(d, nsamp = 6L)
  expect_s3_class(out, "data.frame")
  expect_true(all(names(d) %in% names(out)))
})

test_that("sampling: nsamp controls the number of unique IDs returned", {
  d <- data.frame(ID = rep(1:10, each = 4), y = rnorm(40))
  out <- sampling(d, nsamp = 4L)
  expect_equal(length(unique(out$ID)), 4L)
})

test_that("sampling: default nsamp equals number of unique subjects in data", {
  d <- data.frame(ID = rep(1:5, each = 3), y = rnorm(15))
  out <- sampling(d, uid_colname = "ID")
  expect_equal(length(unique(out$ID)), 5L)
})

test_that("sampling: default ID column is used when uid_colname is omitted", {
  d <- data.frame(ID = rep(1:5, each = 3), y = rnorm(15))
  out <- sampling(d)
  expect_equal(length(unique(out$ID)), 5L)
})

test_that("sampling: default ID column is found even when ID is not the first column", {
  # Regression test: sampling() used to reimplement ID-column detection
  # inline with two bugs of its own -- `"id" %in% colNames` (case-sensitive
  # against the ORIGINAL names, not the lowercased ones) and the same
  # `which("id" %in% colNamesLower)` flaw as `.idColumn()`, which always
  # resolved to `colNames[1]` regardless of where ID actually was. It now
  # delegates to `.idColumn()`.
  d <- data.frame(y = rnorm(15), TIME = rep(0:2, 5), ID = rep(1:5, each = 3))
  out <- sampling(d)
  expect_equal(length(unique(out$ID)), 5L)
})

test_that("sampling: IDs are renumbered 1..nsamp", {
  d <- data.frame(ID = rep(1:5, each = 3), y = rnorm(15))
  out <- sampling(d, nsamp = 5L)
  expect_setequal(unique(out$ID), 1:5)
})

test_that("sampling: total rows equal nsamp times rows-per-subject", {
  d <- data.frame(ID = rep(1:8, each = 4), y = rnorm(32))
  out <- sampling(d, nsamp = 8L)
  expect_equal(nrow(out), 8L * 4L)
})

test_that("sampling: nsamp=2 is the minimum accepted value (lower=2 constraint)", {
  d <- data.frame(ID = rep(1:5, each = 2), y = rnorm(10))
  expect_no_error(sampling(d, nsamp = 2L))
})

test_that("sampling: nsamp=1 throws an error", {
  d <- data.frame(ID = rep(1:5, each = 2), y = rnorm(10))
  expect_error(sampling(d, nsamp = 1L))
})

test_that("sampling: uid_colname parameter is respected", {
  d <- data.frame(SUBJ = rep(11:14, each = 3), y = rnorm(12))
  out <- sampling(d, nsamp = 4L, uid_colname = "SUBJ")
  expect_equal(length(unique(out$SUBJ)), 4L)
})

test_that("sampling: pvalues concentrating weight on one subject runs without error", {
  set.seed(123)
  d <- data.frame(ID = rep(1:5, each = 3), y = rnorm(15))
  pvals <- c(1, 0, 0, 0, 0)
  expect_no_error(sampling(d, nsamp = 5L, pvalues = pvals))
})

test_that("sampling: result only contains rows from sampled subjects", {
  d <- data.frame(ID = rep(1:5, each = 3), y = seq_len(15))
  out <- sampling(d, nsamp = 5L)
  # y values must come from valid rows of d
  expect_true(all(out$y %in% d$y))
})

test_that("sampling: stratified run completes without error", {
  set.seed(42)
  d <- data.frame(
    ID = 1:20,
    group = c(rep("A", 12), rep("B", 8)),
    y = rnorm(20)
  )
  expect_no_error(
    sampling(d, nsamp = 10L, performStrat = TRUE, stratVar = "group")
  )
})

test_that("sampling: stratified draws sample individual subjects within each stratum", {
  # Regression test: the stratified branch used to call
  # `sample(list(uids), ...)` instead of `sample(uids, ...)`, which made
  # every "draw" return the entire uids vector. Downstream,
  # `dat[dat[, uid_colname] == u, ]` then compared the ID column against
  # that whole vector via recycling instead of a single sampled ID, so
  # rows leaked across subjects (and could leak across strata).
  d <- data.frame(
    ID = 1:20,
    group = c(rep("A", 10), rep("B", 10)),
    y = 1:20
  )

  out <- sampling(d, nsamp = 10L, performStrat = TRUE, stratVar = "group")

  # Every output row must be a real (group, y) pair from the source data.
  expect_true(all(paste(out$group, out$y) %in% paste(d$group, d$y)))

  # Rows labeled group "A" must have come from a source subject that is
  # actually in group "A" (and likewise for "B") -- recycling could
  # otherwise pull rows belonging to the other stratum.
  expect_true(all(out$y[out$group == "A"] %in% d$y[d$group == "A"]))
  expect_true(all(out$y[out$group == "B"] %in% d$y[d$group == "B"]))
})

test_that("sampling: stratified draws vary across calls", {
  # Regression test: with `sample(list(uids), ...)`, sampling from a
  # length-1 list with replacement always returns that single element, so
  # two stratified draws were identical regardless of the random seed.
  d <- data.frame(
    ID = 1:30,
    group = c(rep("A", 15), rep("B", 15)),
    y = 1:30
  )

  set.seed(1)
  a <- sampling(d, nsamp = 15L, performStrat = TRUE, stratVar = "group")
  set.seed(2)
  b <- sampling(d, nsamp = 15L, performStrat = TRUE, stratVar = "group")

  expect_false(isTRUE(all.equal(sort(a$y), sort(b$y))))
})

test_that("sampling: performStrat=TRUE with missing stratVar throws an error", {
  d <- data.frame(ID = 1:10, y = rnorm(10))
  expect_error(sampling(d, nsamp = 10L, performStrat = TRUE))
})

test_that("renamed bootstrap helper exports are available", {
  expect_true(is.function(bootstrapNormalizedData))
  expect_true(is.function(bootstrapFoldGen))
  expect_true(is.function(bootstrapOptimUnisampling))
  expect_true(is.function(bootstrapPlot))
  expect_identical(
    exists(
      "bootstrapFit",
      envir = asNamespace("nlmixr2boot"),
      inherits = FALSE
    ),
    FALSE
  )
})

test_that("bootstrapNormalizedData normalizes requested covariates", {
  d <- nlmixr2data::theo_sd
  d$SEX <- 0
  d$SEX[d$ID <= 6] <- 1

  out <- bootstrapNormalizedData(d, covarsVec = "WT", replace = TRUE)

  expect_s3_class(out, "data.frame")
  expect_setequal(names(out), names(d))
  expect_false(identical(out$WT, d$WT))
})

test_that(".idColumn finds the ID column regardless of its position", {
  # Regression test: `colNames[which("id" %in% colNamesLower)]` always
  # returned `colNames[1]` (the FIRST column), because `"id" %in%
  # colNamesLower` collapses to a single TRUE/FALSE before `which()` ever
  # sees it -- it never actually located "id" within colNamesLower.
  dFirst <- data.frame(ID = 1:3, TIME = 1:3, WT = 1:3)
  expect_identical(nlmixr2boot:::.idColumn(dFirst), "ID")

  dNotFirst <- data.frame(TIME = 1:3, DV = 1:3, ID = 1:3, WT = 1:3)
  expect_identical(nlmixr2boot:::.idColumn(dNotFirst), "ID")

  dLowercaseNotFirst <- data.frame(TIME = 1:3, DV = 1:3, id = 1:3, WT = 1:3)
  expect_identical(nlmixr2boot:::.idColumn(dLowercaseNotFirst), "id")

  dNoIdColumn <- data.frame(TIME = 1:3, DV = 1:3, WT = 1:3)
  expect_identical(nlmixr2boot:::.idColumn(dNoIdColumn), "ID")
})

test_that("extractVars(id = 'message') inspects every replicate, not just the last", {
  # Regression test: `for (i in length(res))` iterates exactly once, over
  # the LAST element, so earlier non-empty messages were silently ignored
  # whenever the last replicate's message happened to be empty.
  fitlistMixed <- list(
    list(message = "boundary issue"),
    list(message = "")
  )
  expect_identical(
    nlmixr2boot:::extractVars(fitlistMixed, id = "message"),
    c("boundary issue", "")
  )

  fitlistAllEmpty <- list(
    list(message = ""),
    list(message = "")
  )
  expect_identical(
    nlmixr2boot:::extractVars(fitlistAllEmpty, id = "message"),
    ""
  )
})

test_that("extractVars(id = 'message') does not error on a multi-line message", {
  # Regression test: `(res[[i]] == "") && prev` throws under R >= 4.3 when
  # `res[[i]]` has length > 1, which a multi-line fit message can produce.
  fitlistMultiline <- list(
    list(message = c("line one", "line two")),
    list(message = "")
  )
  expect_no_error(
    nlmixr2boot:::extractVars(fitlistMultiline, id = "message")
  )
})

test_that(".bootstrapCovAsFitCov maps bootstrap names onto fit$cov's naming and order", {
  # fit$cov uses nlmixr2est's internal `om.<eta>` / `cov.<eta_a>.<eta_b>`
  # naming convention; the bootstrap-combined covariance uses `eta.X` /
  # `(eta.X,eta.Y)`. This helper must translate and reorder onto fit$cov's
  # names, not assume it can use its own.
  fitCov <- matrix(
    0,
    4,
    4,
    dimnames = list(
      c("tka", "om.eta.ka", "cov.eta.ka.eta.cl", "om.eta.cl"),
      c("tka", "om.eta.ka", "cov.eta.ka.eta.cl", "om.eta.cl")
    )
  )
  diag(fitCov) <- c(1, 1, 1, 1)
  fitCov["om.eta.ka", "cov.eta.ka.eta.cl"] <- 0.1
  fitCov["cov.eta.ka.eta.cl", "om.eta.ka"] <- 0.1
  fit <- list(cov = fitCov)

  covBoot <- matrix(
    0,
    4,
    4,
    dimnames = list(
      c("tka", "eta.ka", "(eta.ka,eta.cl)", "eta.cl"),
      c("tka", "eta.ka", "(eta.ka,eta.cl)", "eta.cl")
    )
  )
  diag(covBoot) <- c(2, 2, 2, 2)
  covBoot["eta.ka", "(eta.ka,eta.cl)"] <- 0.2
  covBoot["(eta.ka,eta.cl)", "eta.ka"] <- 0.2

  out <- nlmixr2boot:::.bootstrapCovAsFitCov(fit, covBoot)

  expect_false(is.null(out))
  expect_identical(dimnames(out), dimnames(fitCov))
  expect_equal(out["om.eta.ka", "cov.eta.ka.eta.cl"], 0.2)
})

test_that(".bootstrapCovAsFitCov matches an off-diagonal pair regardless of name order", {
  fitCov <- matrix(
    0,
    3,
    3,
    dimnames = list(
      c("om.eta.ka", "cov.eta.ka.eta.cl", "om.eta.cl"),
      c("om.eta.ka", "cov.eta.ka.eta.cl", "om.eta.cl")
    )
  )
  diag(fitCov) <- 1
  fit <- list(cov = fitCov)

  # bootstrap names the pair in the opposite order to fit$cov's "cov." name
  covBoot <- matrix(
    0,
    3,
    3,
    dimnames = list(
      c("eta.ka", "(eta.cl,eta.ka)", "eta.cl"),
      c("eta.ka", "(eta.cl,eta.ka)", "eta.cl")
    )
  )
  diag(covBoot) <- 1

  out <- nlmixr2boot:::.bootstrapCovAsFitCov(fit, covBoot)
  expect_false(is.null(out))
})

test_that(".bootstrapCovAsFitCov refuses a mismatched parameter set rather than guessing", {
  fitCov <- matrix(
    0,
    3,
    3,
    dimnames = list(
      c("tka", "om.eta.ka", "om.eta.cl"),
      c("tka", "om.eta.ka", "om.eta.cl")
    )
  )
  diag(fitCov) <- 1
  fit <- list(cov = fitCov)

  # missing the "eta.cl" column entirely
  covBoot <- matrix(
    0,
    2,
    2,
    dimnames = list(c("tka", "eta.ka"), c("tka", "eta.ka"))
  )
  diag(covBoot) <- 1

  expect_null(nlmixr2boot:::.bootstrapCovAsFitCov(fit, covBoot))
})

test_that(".bootstrapCovAsFitCov refuses a non-positive-definite matrix", {
  fitCov <- matrix(
    0,
    2,
    2,
    dimnames = list(c("tka", "om.eta.ka"), c("tka", "om.eta.ka"))
  )
  diag(fitCov) <- 1
  fit <- list(cov = fitCov)

  # a valid correlation-like matrix requires |off-diag| <= 1 * sqrt(prod(diag));
  # this one is not positive definite
  covBoot <- matrix(
    c(1, 5, 5, 1),
    2,
    2,
    dimnames = list(c("tka", "eta.ka"), c("tka", "eta.ka"))
  )

  expect_null(nlmixr2boot:::.bootstrapCovAsFitCov(fit, covBoot))
})

test_that(".bootstrapCovAsFitCov returns NULL when fit$cov is unavailable", {
  covBoot <- matrix(
    1,
    1,
    1,
    dimnames = list("tka", "tka")
  )
  expect_null(nlmixr2boot:::.bootstrapCovAsFitCov(list(cov = NULL), covBoot))
})

test_that("bootstrapNormalizedData gives the same result regardless of ID column position", {
  d <- nlmixr2data::theo_sd
  dReordered <- d[, c("TIME", "DV", "ID", "AMT", "EVID", "CMT", "WT")]

  out <- bootstrapNormalizedData(d, covarsVec = "WT", replace = TRUE)
  outReordered <- bootstrapNormalizedData(
    dReordered,
    covarsVec = "WT",
    replace = TRUE
  )

  expect_equal(
    out$WT[order(d$ID)],
    outReordered$WT[order(dReordered$ID)]
  )
})

test_that("bootstrapFoldGen returns a fold column", {
  d <- nlmixr2data::theo_sd

  out <- bootstrapFoldGen(d, nfold = 5, stratVar = "CMT")

  expect_s3_class(out, "data.frame")
  expect_true("fold" %in% names(out))
  expect_lte(length(unique(out$fold)), 5L)
})

test_that("bootstrapFoldGen assigns real folds to every stratum, not just the first", {
  # Regression test: `for (i in 1:seq_along(numInClass))` collapses to
  # `for (i in 1:1)` because `1:x` only uses the first element of a
  # multi-element `x`, so the loop used to process only the first class
  # and every other class's rows were left at their initial fold = 0
  # (an invalid fold, since folds are numbered 1..nfold). `theo_sd`'s CMT
  # column has two strata (1 and 2), so this catches it directly.
  d <- nlmixr2data::theo_sd

  out <- bootstrapFoldGen(d, nfold = 5, stratVar = "CMT")

  expect_false(any(out$fold == 0))
  expect_true(all(out$fold %in% 1:5))
  # Every stratum -- including ones after the first -- must actually use
  # more than one fold when it has enough rows to do so.
  foldsPerStratum <- tapply(out$fold, out$CMT, function(x) length(unique(x)))
  expect_true(all(foldsPerStratum > 1))
})

test_that("bootstrapOptimUnisampling returns requested number of samples", {
  set.seed(42)

  out <- bootstrapOptimUnisampling(
    xvec = c(6.7, 140),
    N = 50,
    medValue = 71.7,
    floorT = FALSE
  )

  expect_type(out, "double")
  expect_length(out, 50L)
})

# Subject-level (not row-level) sampling with replacement,
# variable rows per subject
# ---------------------------------------------------------------------
# Build a dataset where subjects have *different* row counts so any
# row-level sampling would give a different row total than subject-level.
#   Subject 1: 2 rows  (y = 1, 2)
#   Subject 2: 5 rows  (y = 3, 4, 5, 6, 7)
#   Subject 3: 3 rows  (y = 8, 9, 10)

test_that("sampling: samples by subject, not by row (unit is subject)", {
  d <- data.frame(
    ID = c(rep(1L, 2L), rep(2L, 5L), rep(3L, 3L)),
    y = 1:10
  )
  # Pin subject 2 (5 rows) with full weight so we know exactly what is drawn.
  out <- sampling(d, nsamp = 3L, pvalues = c(0, 1, 0))
  # All three draws are subject 2 → 3 × 5 = 15 rows
  expect_equal(nrow(out), 15L)
  # Every y value must belong to subject 2 (original y 3..7)
  expect_true(all(out$y %in% 3:7))
})

test_that("sampling: subject sampled multiple times yields multiple copies of all its rows", {
  d <- data.frame(
    ID = c(rep(1L, 3L), rep(2L, 3L)),
    TIME = rep(c(0, 1, 2), 2L),
    y = c(10, 11, 12, 20, 21, 22)
  )
  # Force subject 1 (y = 10, 11, 12) to always be drawn.
  out <- sampling(d, nsamp = 2L, pvalues = c(1, 0))
  # 2 draws of subject 1 × 3 rows = 6 rows
  expect_equal(nrow(out), 6L)
  expect_true(all(out$y %in% c(10, 11, 12)))
  # Two distinct new IDs are assigned
  expect_equal(length(unique(out$ID)), 2L)
})

test_that("sampling: with-replacement allows the same subject to appear more than once", {
  d <- data.frame(
    ID = c(rep(1L, 4L), rep(2L, 4L), rep(3L, 4L)),
    y = 1:12
  )
  # Give all weight to subject 1; nsamp=3 means three copies of subject 1.
  out <- sampling(d, nsamp = 3L, pvalues = c(1, 0, 0))
  # 3 copies × 4 rows = 12 rows
  expect_equal(nrow(out), 12L)
  # All y values come from subject 1 (original y 1..4)
  expect_true(all(out$y %in% 1:4))
})

test_that("sampling: variable row counts — subject with 1 row sampled 3× gives 3 rows", {
  # Subjects 1, 2, 3 have 1, 3, 5 rows respectively.
  d <- data.frame(
    ID = c(1L, rep(2L, 3L), rep(3L, 5L)),
    y = 1:9
  )
  # Pin all weight on subject 1 (1 row): 3 draws × 1 row = 3 rows total.
  out <- sampling(d, nsamp = 3L, pvalues = c(1, 0, 0))
  expect_equal(nrow(out), 3L)
  expect_true(all(out$y %in% 1L))
})

test_that("sampling: variable row counts — subject with 5 rows sampled 3× gives 15 rows", {
  # Subjects 1, 2, 3 have 1, 3, 5 rows respectively.
  d <- data.frame(
    ID = c(1L, rep(2L, 3L), rep(3L, 5L)),
    y = 1:9
  )
  # Pin all weight on subject 3 (5 rows): 3 draws × 5 rows = 15 rows total.
  out <- sampling(d, nsamp = 3L, pvalues = c(0, 0, 1))
  expect_equal(nrow(out), 15L)
  expect_true(all(out$y %in% 5:9))
})

test_that("sampling: each new ID in output maps to exactly one subject's full row block", {
  d <- data.frame(
    ID = c(rep(1L, 2L), rep(2L, 4L)),
    TIME = c(1, 2, 1, 2, 3, 4),
    y = c(10, 11, 20, 21, 22, 23)
  )
  # Draw subject 2 twice, subject 1 once (nsamp=3)
  out <- sampling(d, nsamp = 3L, pvalues = c(0, 1))
  # 3 draws of subject 2 × 4 rows = 12 rows; 3 unique new IDs
  expect_equal(nrow(out), 12L)
  expect_equal(length(unique(out$ID)), 3L)
  # Every new-ID group has exactly 4 rows (subject 2's row count)
  counts <- table(out$ID)
  expect_true(all(counts == 4L))
})

# =============================================================================
# Integration tests (require model fitting)
# =============================================================================

withr::with_tempdir({
  test_that("sampling should return different datasets at each call", {
    a <- digest::digest(sampling(nlmixr2data::theo_sd))
    b <- digest::digest(sampling(nlmixr2data::theo_sd))
    expect_false(isTRUE(all.equal(a, b)))
  })

  test_that("resuming the fit should not return the same datasets as before", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        label("Log Ka")
        tcl <- 1
        label("Log Cl")
        tv <- 3.45
        label("log V")
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <-
        nlmixr2est::nlmixr(
          one.cmt,
          nlmixr2data::theo_sd,
          est = "focei",
          control = list(print = 0, eval.max = 10),
          table = list(npde = TRUE, cwres = TRUE)
        )
    ))

    fit1 <- suppressMessages(runBootstrap(fit, nboot = 2, restart = TRUE))
    suppressMessages(runBootstrap(fit, nboot = 4, restart = FALSE))

    output_dir <- fit1$outputDir # absolute path set by runBootstrap
    cache <- nlmixr2utils::taskCache(output_dir, "boot_data")
    fitdata <- lapply(as.character(1:4), cache$get)

    a <- digest::digest(fitdata[[1]])
    b <- digest::digest(fitdata[[3]])
    expect_false(isTRUE(all.equal(a, b)))

    a <- digest::digest(fitdata[[2]])
    b <- digest::digest(fitdata[[4]])
    expect_false(isTRUE(all.equal(a, b)))

    unlink(output_dir, recursive = TRUE, force = TRUE)
  })

  test_that("different confidence levels should result in different bands", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        label("Log Ka")
        tcl <- 1
        label("Log Cl")
        tv <- 3.45
        label("log V")
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <-
        nlmixr2(
          one.cmt,
          nlmixr2data::theo_sd,
          est = "focei",
          control = list(print = 0, eval.max = 10),
          table = list(npde = TRUE, cwres = TRUE)
        )
    ))

    suppressMessages(
      fitlist <- nlmixr2boot:::modelBootstrap(fit, nboot = 4, restart = TRUE)[[
        1
      ]]
    )
    bootSummary1 <- nlmixr2boot:::getBootstrapSummary(fitlist, ci = 0.95)
    bootSummary2 <- nlmixr2boot:::getBootstrapSummary(fitlist, ci = 0.75)

    expect_true(all(
      bootSummary1$Estimate < bootSummary2$Estimate
    ))

    expect_true(all(
      bootSummary1$parFixedDf$confUpper > bootSummary2$parFixedDf$confUpper
    ))

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) {
        unlink(x, recursive = TRUE, force = TRUE)
      }
    )
  })

  test_that("runBootstrap attaches real covMatrix/corMatrix, not NULL", {
    # Regression test: getBootstrapSummary() named these list elements
    # `covMatrixCombined`/`corMatrixCombined`, but runBootstrap() read
    # `bootSummary$omega$covMatrix`/`$corMatrix` -- a name that never
    # existed -- so `fit$bootstrap$covMatrix`/`$corMatrix` were always NULL.
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    suppressMessages(
      runBootstrap(fit, nboot = 4, restart = TRUE, workers = 1L)
    )

    expect_true(is.matrix(fit$bootstrap$covMatrix))
    expect_true(is.matrix(fit$bootstrap$corMatrix))
    expect_true(all(dim(fit$bootstrap$covMatrix) > 0))
    expect_equal(dim(fit$bootstrap$covMatrix), dim(fit$bootstrap$corMatrix))

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap registers a bootstrap covariance usable via nlmixr2est::setCov()", {
    # Confirms the remaining piece of the original setCov(fit, "boot10")
    # example actually works now: runBootstrap() registers the combined
    # bootstrap covariance into fit$env$covList under "boot<nboot>", using
    # nlmixr2est's own om./cov. naming (via .bootstrapCovAsFitCov()), so
    # setCov() can switch the fit's active covariance to it.
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    # Needs enough replicates, relative to the 7 estimated parameters here
    # (4 theta + 3 diagonal omega), for a full-rank covariance estimate.
    suppressMessages(
      runBootstrap(fit, nboot = 20, restart = TRUE, workers = 1L)
    )

    expect_true("boot20" %in% names(fit$env$covList))

    origSe <- fit$parFixedDf$SE
    suppressMessages(suppressWarnings(nlmixr2est::setCov(fit, "boot20")))

    expect_identical(fit$covMethod, "boot20")
    expect_false(isTRUE(all.equal(fit$parFixedDf$SE, origSe)))

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("getBootstrapSummary: stdErrType 'sd' and 'se' give different CIs", {
    # Regression test: both branches only checked `stdErrType != "perc"`,
    # so "sd" and "se" produced identical confidence intervals despite
    # being documented as distinct (raw bootstrap SD vs. an SE derived
    # from nSampIndiv).
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    suppressMessages(
      fitlist <- nlmixr2boot:::modelBootstrap(fit, nboot = 4, restart = TRUE)[[
        1
      ]]
    )

    bootSummarySd <- nlmixr2boot:::getBootstrapSummary(
      fitlist,
      ci = 0.95,
      stdErrType = "sd"
    )
    bootSummarySe <- nlmixr2boot:::getBootstrapSummary(
      fitlist,
      ci = 0.95,
      stdErrType = "se",
      nSampIndiv = length(unique(nlmixr2data::theo_sd$ID))
    )

    expect_false(isTRUE(all.equal(
      bootSummarySd$parFixedDf$confUpper,
      bootSummarySe$parFixedDf$confUpper
    )))

    # "se" without nSampIndiv must fail loudly rather than silently produce
    # an empty/garbage confidence interval (sd / sqrt(NULL) is numeric(0)).
    expect_error(
      nlmixr2boot:::getBootstrapSummary(fitlist, ci = 0.95, stdErrType = "se")
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("expected columns in fit$parFixedDf object should match", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        label("Log Ka")
        tcl <- 1
        label("Log Cl")
        tv <- 3.45
        label("log V")
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <-
        nlmixr2(
          one.cmt,
          nlmixr2data::theo_sd,
          est = "focei",
          control = list(print = 0, eval.max = 10),
          table = list(npde = TRUE, cwres = TRUE)
        )
    ))

    colsBefore <- colnames(fit$parFixedDf)
    suppressMessages(
      fitlist <- nlmixr2boot:::modelBootstrap(fit, nboot = 4, restart = TRUE)[[
        1
      ]]
    )

    bootSummary <- nlmixr2boot:::getBootstrapSummary(fitlist, ci = 0.95)

    colsAfter <- colnames(fit$parFixedDf)

    expect_equal(colsAfter, colsBefore)

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) {
        unlink(x, recursive = TRUE, force = TRUE)
      }
    )
  })

  test_that("saem bootstrap", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        label("Log Ka")
        tcl <- 1
        label("Log Cl")
        tv <- 3.45
        label("log V")
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }

    skip_if_not_installed("rxode2")
    fit <- try(
      suppressMessages(suppressWarnings(
        nlmixr2est::nlmixr(
          one.cmt,
          nlmixr2data::theo_sd,
          est = "saem",
          control = list(print = 0, nBurn = 10, nEm = 20),
          table = list(npde = TRUE, cwres = TRUE)
        )
      )),
      silent = TRUE
    )
    if (inherits(fit, "try-error")) {
      skip("SAEM fit setup failed in this environment")
    }
    fit1 <- NULL
    suppressMessages(
      expect_error(fit1 <- runBootstrap(fit, nboot = 2, restart = TRUE), NA)
    )

    unlink(fit1$outputDir, recursive = TRUE, force = TRUE)
  })

  # ---------------------------------------------------------------------------
  # workers parameter
  # ---------------------------------------------------------------------------

  test_that("runBootstrap: workers=1 completes without error", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10),
        table = list(npde = TRUE, cwres = TRUE)
      )
    ))
    suppressMessages(
      expect_no_error(
        runBootstrap(
          fit,
          nboot = 2,
          restart = TRUE,
          workers = 1L
        )
      )
    )
    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap: workers=NULL and workers=1 produce same structure", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    suppressMessages({
      res_seq <- runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = NULL
      )
      res_w1 <- runBootstrap(
        fit,
        nboot = 2,
        restart = FALSE,
        workers = 1L
      )
    })

    # Both return a named list with the same top-level keys
    expect_named(res_seq, names(res_w1))

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap: rxThreads is accepted and does not change results shape", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    suppressMessages(
      res <- runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = 1L,
        rxThreads = 1L
      )
    )

    expect_named(
      res,
      c("seed", "results", "summary", "model", "outputDir", "timestamp", "plotData")
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap: prints the exact effective workers/rxThreads console numbers", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    expect_message(
      runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = 1L,
        rxThreads = 3L
      ),
      "threads / worker.*3"
    )

    # Pins the new banner line this task added in modelBootstrap() itself
    # (step 6c), as distinct from nlmixr2utils::.withWorkerPlan()'s own
    # "rxode2 threads / worker : N" status line asserted above.
    expect_message(
      runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = 1L,
        rxThreads = 3L
      ),
      "rxode2 threads\\s*:\\s*3 per worker"
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap: workers * rxThreads exceeding cores aborts (mocked core count)", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    skip_if_not_installed("future")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10)
      )
    ))

    testthat::local_mocked_bindings(
      .resolveTotalCores = function() 4L,
      .package = "nlmixr2utils"
    )

    expect_error(
      suppressMessages(runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = 2L,
        rxThreads = 3L
      ))
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap writes canonical raw results for downstream reuse", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    skip_if_not_installed("rxode2")
    suppressMessages(suppressWarnings(
      fit <- nlmixr2(
        one.cmt,
        nlmixr2data::theo_sd,
        est = "focei",
        control = list(print = 0, eval.max = 10),
        table = list(npde = TRUE, cwres = TRUE)
      )
    ))

    res <- suppressMessages(
      runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = 1L
      )
    )
    raw <- nlmixr2utils::readRawResults(res$outputDir)

    expect_equal(raw$sample, 0:2)
    expect_equal(raw$source, rep("bootstrap", 3L))
    expect_equal(raw$role, c("reference", "sample", "sample"))

    parsed <- nlmixr2utils::parseRawResultsParams(
      raw,
      fit,
      filter = quote(role == "sample" & !is.na(objf))
    )
    expect_true(length(parsed) >= 1L)
    expect_true(all(vapply(
      parsed,
      function(x) "theta" %in% names(x),
      logical(1)
    )))

    unlink(res$outputDir, recursive = TRUE, force = TRUE)
  })
})
