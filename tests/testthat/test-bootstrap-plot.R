library(nlmixr2utils)

skip_on_cran()

# =============================================================================
# Unit tests: plot data and plot construction (no model fitting)
# =============================================================================

test_that(".bootstrapPlotData builds the reference and empirical curves", {
  pd <- nlmixr2boot:::.bootstrapPlotData(
    delta = c(3, -1, 8, 5),
    nPar = 4L,
    nboot = 5L,
    outputDir = tempdir()
  )
  expect_identical(pd$deltaN, 4L)
  expect_identical(pd$nPar, 4L)
  expect_identical(pd$nboot, 5L)
  emp <- pd$chisq[as.integer(pd$chisq$Distribution) == 2L, ]
  # absolute values, sorted
  expect_equal(emp$deltaofv, c(1, 3, 5, 8))
  expect_equal(emp$quantiles, (1:4) / 4)
  ref <- pd$chisq[as.integer(pd$chisq$Distribution) == 1L, ]
  expect_equal(ref$deltaofv, qchisq(seq(0, 0.99, 0.01), df = 4))
  expect_equal(pd$df2, round(mean(c(1, 3, 5, 8))))
  expect_equal(nrow(pd$dfD), 2L)
})

test_that(".bootstrapPlotData handles a single replicate", {
  pd <- nlmixr2boot:::.bootstrapPlotData(2, nPar = 3L, nboot = 1L, outputDir = tempdir())
  expect_identical(pd$deltaN, 1L)
  expect_equal(pd$dfD$deltaofv[1], 2)
})

test_that(".bootstrapPlotGg returns a ggplot with and without ggtext", {
  pd <- nlmixr2boot:::.bootstrapPlotData(
    c(1, 2, 4, 7, 9),
    nPar = 3L,
    nboot = 5L,
    outputDir = tempdir()
  )
  p <- nlmixr2boot:::.bootstrapPlotGg(pd)
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$title, "reference")
  # The fallback without ggtext used to replace the plot by a bare labs() object
  local_mocked_bindings(
    requireNamespace = function(package, ..., quietly = TRUE) FALSE,
    .package = "base"
  )
  p2 <- nlmixr2boot:::.bootstrapPlotGg(pd)
  expect_s3_class(p2, "ggplot")
  expect_false(grepl("<span", p2$labels$title, fixed = TRUE))
})

test_that("bootstrapPlot.default plots a runBootstrap() result list and rejects others", {
  pd <- nlmixr2boot:::.bootstrapPlotData(c(1, 2, 3), nPar = 2L, nboot = 3L, outputDir = tempdir())
  expect_s3_class(bootstrapPlot(list(plotData = pd)), "ggplot")
  expect_error(bootstrapPlot(list(plotData = NULL)), "runBootstrap")
  expect_error(bootstrapPlot(1), "runBootstrap")
})

# =============================================================================
# Integration tests (require model fitting)
# =============================================================================

withr::with_tempdir({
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

  test_that("bootstrapPlot works after runBootstrap() without plotHist", {
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(suppressWarnings(nlmixr2est::nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0)
    )))
    res <- suppressMessages(runBootstrap(fit, nboot = 3, restart = TRUE, fitName = "plotfit"))
    expect_null(res$plotData)
    expect_null(fit$bootstrap$plotData)

    p <- suppressMessages(bootstrapPlot(fit))
    expect_s3_class(p, "ggplot")
    pd <- fit$bootstrap$plotData
    expect_false(is.null(pd))
    expect_identical(pd$nboot, 3)
    expect_identical(pd$nPar, 7L)
    expect_true(pd$deltaN >= 1L && pd$deltaN <= 3L)

    # posthoc evaluations are cached next to the fits and reused
    cache <- nlmixr2utils::taskCache(res$outputDir, "posthoc")
    expect_true("reference" %in% cache$keys())
    expect_true(length(cache$keys()) >= pd$deltaN + 1L)

    # the reference evaluation reproduces the original FOCEi objective function
    expect_equal(cache$get("reference"), fit$objf, tolerance = 1e-3)
  })

  test_that("runBootstrap(plotHist = TRUE) stores the plot data and bootstrapPlot uses it", {
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(suppressWarnings(nlmixr2est::nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0)
    )))
    res <- suppressMessages(runBootstrap(
      fit,
      nboot = 3,
      restart = TRUE,
      plotHist = TRUE,
      fitName = "plotfit2"
    ))
    expect_false(is.null(res$plotData))
    expect_identical(fit$bootstrap$plotData, res$plotData)
    expect_s3_class(bootstrapPlot(res), "ggplot")
    expect_s3_class(bootstrapPlot(fit), "ggplot")

    # extending the run invalidates the stored data; bootstrapPlot recomputes
    suppressMessages(runBootstrap(fit, nboot = 4, fitName = "plotfit2"))
    expect_null(fit$bootstrap$plotData)
    suppressMessages(bootstrapPlot(fit))
    expect_identical(fit$bootstrap$plotData$nboot, 4)
  })

  test_that("the reference evaluation uses the fit's interaction (proportional error)", {
    # Regression test: est = "posthoc" defaults to FOCE (interaction = FALSE),
    # which for a model with proportional error gives a different objective
    # function than the FOCEi fit and shifts every Delta-OFV.
    skip_if_not_installed("nlmixr2data")
    one.cmt.prop <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.3
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(nlmixr2est::nlmixr(
      one.cmt.prop,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0)
    )))
    expect_identical(nlmixr2boot:::.bootstrapInteraction(fit), 1L)
    ref <- nlmixr2boot:::.bootstrapPosthocObjf(
      fit$finalUiEnv,
      nlme::getData(fit),
      nlmixr2boot:::.bootstrapInteraction(fit)
    )
    expect_equal(ref, fit$objf, tolerance = 0.01)
  })

  test_that("bootstrapPlot errors clearly without bootstrap results", {
    skip_if_not_installed("nlmixr2data")
    fit <- suppressMessages(suppressWarnings(nlmixr2est::nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0)
    )))
    expect_error(bootstrapPlot(fit), "runBootstrap")
  })
})
