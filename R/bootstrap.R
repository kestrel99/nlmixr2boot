# Function to calculate population standard deviation from group means
#' @param x vector of values to calculate standard deviation.
#' @return population standard deviation
#' @noRd
.sd.p <- function(x) {
  sd(x) * sqrt((length(x) - 1) / length(x))
}

.bootstrapEnv <- new.env(parent = emptyenv())
.bootstrapEnv$nSampIndiv <- 0L

#' Given a data frame extract column corresponding to individual ID
#'
#' @param data given data frame
#'
#' @return column name of individual
#' @noRd
.idColumn <- function(data) {
  checkmate::assertDataFrame(data, col.names = "named")
  colNames <- colnames(data)
  colNamesLower <- tolower(colNames)
  if ("id" %in% colNamesLower) {
    uidCol <- colNames[which(colNamesLower == "id")]
  } else {
    uidCol <- "ID"
  }
  uidCol
}

#' Function to return pop mean, pop std of a given covariate
#'
#' @param data given data frame
#' @param covariate the covariate that needs popmean,stdev
#'
#' @return list containing values of population mean, standard deviation
#' @noRd
.popMeanStd <- function(data, covariate) {
  checkmate::assertDataFrame(data, col.names = "named")
  checkmate::assertCharacter(covariate, len = 1, any.missing = FALSE)

  if (inherits(try(str2lang(covariate)), "try-error")) {
    stop("`varName` must be a valid R expression", call. = FALSE)
  }

  .new <- intersect(names(data), covariate)
  if (length(.new) == 0L) {
    stop("covariate specified not in original dataset", call. = FALSE)
  }

  # extract Individual ID from data frame

  uidCol <- .idColumn(data) # nolint: object_usage_linter.
  # mean by groups (Individual)
  groupMeans <- with(
    data,
    ave(get(covariate), get(uidCol), FUN = function(x) mean(x, na.rm = TRUE))
  )
  # pop mean
  popMean <- mean(groupMeans, na.rm = TRUE)
  # pop std
  popStd <- .sd.p(groupMeans)

  .meanStd <- c(popMean, popStd)
  names(.meanStd) <- c("popmean", "popstd")
  .meanStd
}

#' Function to return normalization column of a covariates
#'
#' @param data given a data frame
#' @param covariate the covariate that needs normalization
#'
#' @return data frame with normalized covariate
#' @noRd
.normalizeDf <- function(data, covariate, sub = TRUE) {
  checkmate::assertDataFrame(data, col.names = "named")
  checkmate::assertCharacter(covariate, len = 1, any.missing = FALSE)

  if (inherits(try(str2lang(covariate)), "try-error")) {
    stop("`varName` must be a valid R expression", call. = FALSE)
  }
  .new <- intersect(names(data), covariate)
  if (length(.new) == 0L) {
    stop("covariate specified not in original dataset")
  }

  if (is.factor(data[[covariate]])) {
    data
  } else {
    # Column name for the standardized covariate
    datColNames <- paste0("normalized_", covariate)
    # popMean
    .popMean <- .popMeanStd(data, covariate)[[1]]
    # popStdev
    .popStd <- .popMeanStd(data, covariate)[[2]]
    # add standardized covariate values to the data frame
    data[, datColNames] <- (data[, covariate] - .popMean) / (.popStd)
    data
  }
}

#' Function to return data of normalized covariates
#'
#' @param data a dataframe with covariates to normalize
#' @param covarsVec a list of covariate names (parameters) that need to be estimates
#' @param replace replace the original covariate data with normalized data for easier updated model.
#'
#' @return data frame with all normalized covariates
#' @author Vishal Sarsani
#' @export
#'
#' @examples
#'
#' d <- nlmixr2data::theo_sd
#' d$SEX <- 0
#' d$SEX[d$ID <= 6] <- 1
#'
#' covarsVec <- c("WT")
#'
#' # Normalized covariate (replaced)
#' df1 <- bootstrapNormalizedData(d, covarsVec, replace = TRUE)
#'
#' # Normalized covariate (without replacement)
#' df2 <- bootstrapNormalizedData(d, covarsVec, replace = FALSE)
bootstrapNormalizedData <- function(data, covarsVec, replace = TRUE) {
  checkmate::assertCharacter(covarsVec)
  .normalizedDFs <- lapply(covarsVec, .normalizeDf, data = data)

  # final data frame of normalized covariates
  if (replace) {
    .dat <- Reduce(merge, .normalizedDFs)
    dropnormPrefix <- function(x) {
      colnames(x) <- gsub("normalized_", "", colnames(x))
      x
    }
    catCheck <- intersect(covarsVec, names(Filter(is.factor, data)))
    .dat <- cbind(
      .dat[, !names(.dat) %in% covarsVec],
      subset(.dat, select = catCheck)
    )
    .finalDf <- dropnormPrefix(.dat)
  } else {
    .finalDf <- Reduce(merge, .normalizedDFs)
  }
  .finalDf
}

#' Stratified cross-validation fold generator function, inspired from the caret
#'
#' @param data data frame used in the analysis
#' @param nfold number of k-fold cross validations. Default is 5
#' @param stratVar  Stratification Variable. Default is NULL and ID is used for CV
#' @return return data.frame with the fold column attached
#' @author Vishal Sarsani, caret
#' @export
#'
#' @examples
#' d <- nlmixr2data::theo_sd
#' d$SEX <- 0
#' d$SEX[d$ID <= 6] <- 1
#'
#' covarsVec <- c("WT")
#'
#' # Stratified cross-validation data with CMT
#' df1 <- bootstrapFoldGen(d, nfold = 5, stratVar = "CMT")
#'
#' # Stratified cross-validation data with ID (individual)
#' df2 <- bootstrapFoldGen(d, nfold = 5, stratVar = NULL)
bootstrapFoldGen <- function(data, nfold = 5, stratVar = NULL) {
  # check if data frame
  checkmate::assertDataFrame(data, min.cols = 7)
  # check if user want to stratify on a variable , if not default is on individual
  if (!is.null(stratVar)) {
    checkmate::assertCharacter(stratVar, len = 1, any.missing = FALSE)
    stratCheck <- intersect(names(data), stratVar)
    if (!is.null(stratCheck)) {
      y <- data[, stratCheck]
    } else {
      stop(paste0(stratVar, "not in the data to stratify"), call. = FALSE)
    }
  } else {
    # extract ID column from the data frame
    ID <- .idColumn(data)
    # Extract list of individuals
    y <- unique(data[, ID])
  }
  ## Group based on magnitudes and sample within groups
  if (is.numeric(y)) {
    ## Group the numeric data based on their magnitudes
    ## and sample within those groups.

    ## When the number of samples is low, we may have
    ## issues further slicing the numeric data into
    ## groups. The number of groups will depend on the
    ## ratio of the number of folds to the sample size.
    ## At most, we will use quantiles. If the sample
    ## is too small, we just do regular unstratified
    ## CV
    cuts <- floor(length(y) / nfold)
    if (cuts < 2) {
      cuts <- 2
    }
    if (cuts > 5) {
      cuts <- 5
    }
    y <- cut(
      y,
      unique(quantile(y, probs = seq(0, 1, length = cuts), na.rm = TRUE)),
      include.lowest = TRUE
    )
  }

  if (nfold < length(y)) {
    ## reset levels so that the possible levels and
    ## the levels in the vector are the same
    y <- factor(as.character(y))
    numInClass <- table(y)
    foldVector <- vector(mode = "integer", length(y))

    ## For each class, balance the fold allocation as far
    ## as possible, then resample the remainder.
    ## The final assignment of folds is also randomized.
    for (i in seq_along(numInClass)) {
      ## create a vector of integers from 1:k as many times as possible without
      ## going over the number of samples in the class. Note that if the number
      ## of samples in a class is less than k, nothing is producd here.
      seqVector <- rep(1:nfold, numInClass[i] %/% nfold)
      ## add enough random integers to get  length(seqVector) == numInClass[i]
      if (numInClass[i] %% nfold > 0) {
        seqVector <- c(seqVector, sample(1:nfold, numInClass[i] %% nfold))
      }
      ## shuffle the integers for fold assignment and assign to this classes's data
      foldVector[which(y == dimnames(numInClass)$y[i])] <- sample(seqVector)
    }
  } else {
    foldVector <- seq(along = y)
  }

  out <- foldVector

  if (!is.null(stratVar)) {
    out <- cbind(data, fold = out)
  } else {
    indv <- unique(data[, ID])
    out <- merge(data, cbind(ID = indv, fold = out))
  }
  out
}

#' Sample from uniform distribution by optim
#'
#' @param xvec A vector of min,max values . Ex:c(10,20)
#' @param N Desired number of values
#' @param medValue  Desired Median
#' @param floorT boolean indicating whether to round up
#'
#' @return Samples with approx desired median.
#' @author Vishal Sarsani
#' @export
#'
#' @examples
#' # Simulate 1000 creatine clearance values with median of 71.7 within range of c(6.7,140)
#' creatCl <- bootstrapOptimUnisampling(xvec = c(6.7, 140), N = 1000, medValue = 71.7, floorT = FALSE)
bootstrapOptimUnisampling <- function(xvec, N = 1000, medValue, floorT = TRUE) {
  # Function to calculate distance between sampling median and desired
  fun <- function(xvec, N = 1000) {
    xmin <- xvec[1]
    xmax <- xvec[2]
    if (floorT) {
      x <- floor(stats::runif(N, xmin, xmax))
    } else {
      x <- stats::runif(N, xmin, xmax)
    }
    xdist <- (median(x) - medValue)^2
    xdist
  }
  # Optimization
  xr <- stats::optim(xvec, fun)
  xrmin <- xr$par[[1]]
  xrmax <- xr$par[[2]]
  sampled <- stats::runif(N, min = xr$par[[1]], max = xr$par[[2]])
  if (xrmin == xvec[1] && xrmax == xvec[2] && floorT) {
    return(floor(sampled))
  } else if (xrmin == xvec[1] && xrmax == xvec[2]) {
    return(sampled)
  }
  bootstrapOptimUnisampling(xvec, N = N, medValue = medValue, floorT = floorT)
}

#' Format confidence bounds for a variable into bracketed notation using string formatting
#'
#' @param var a list of values for the varaible
#' @param confLower the lower bounds for each of the values
#' @param confUpper the upper bounds for each of the values
#' @param sigdig the number of significant digits
#' @author Vipul Mann
#' @noRd
addConfboundsToVar <- function(var, confLower, confUpper, sigdig = 3) {
  res <- lapply(seq_along(var), function(idx) {
    paste0(
      signif(var[idx], sigdig),
      " (",
      signif(confLower[idx], sigdig),
      ", ",
      signif(confUpper[idx], sigdig),
      ")"
    )
  })
  unlist(res)
}

.bootstrapRecord <- function(success, value = NULL, error = NA_character_) {
  list(
    success = isTRUE(success),
    value = value,
    error = if (length(error) == 0L) {
      NA_character_
    } else {
      as.character(error[[1L]])
    }
  )
}

.bootstrapModelValue <- function(fit) {
  list(
    omega = fit$omega,
    parFixedDf = fit$parFixedDf[, c("Estimate", "Back-transformed")],
    message = fit$message,
    warnings = fit$warnings
  )
}

.bootstrapSuccessfulValues <- function(records) {
  Filter(
    Negate(is.null),
    lapply(records, function(record) {
      if (isTRUE(record$success)) record$value else NULL
    })
  )
}

.bootstrapMasterSeed <- function(outputDir) {
  path <- file.path(outputDir, "boot_seed.rds")
  if (!file.exists(path)) {
    return(NULL)
  }

  payload <- readRDS(path)
  if (is.list(payload) && !is.null(payload$master_seed)) {
    return(as.integer(payload$master_seed[[1L]]))
  }
  if (is.numeric(payload) && length(payload) == 1L) {
    return(as.integer(payload[[1L]]))
  }
  NA_integer_
}

.bootstrapRawResults <- function(fit, fitName, fitRecords, nboot) {
  schema <- nlmixr2utils::rawResultsSchema(fit)
  rows <- vector("list", nboot + 1L)
  rows[[1L]] <- nlmixr2utils::rawResultsRow(
    fit = fit,
    source = "bootstrap",
    hypothesis = "reference",
    sample = 0L,
    modelLabel = fitName,
    role = "reference",
    schema = schema
  )

  for (i in seq_len(nboot)) {
    record <- fitRecords[[i]]
    rows[[i + 1L]] <- if (isTRUE(record$success) && !is.null(record$value)) {
      nlmixr2utils::rawResultsRow(
        fit = record$value,
        source = "bootstrap",
        hypothesis = "sample",
        sample = i,
        modelLabel = fitName,
        role = "sample",
        schema = schema
      )
    } else {
      nlmixr2utils::rawResultsRow(
        fit = NULL,
        source = "bootstrap",
        hypothesis = "sample",
        sample = i,
        modelLabel = fitName,
        role = "sample",
        errorMessage = record$error,
        minimizationSuccessful = 0L,
        covarianceStepSuccessful = 0L,
        schema = schema
      )
    }
  }

  do.call(rbind, rows)
}

#' Translate a bootstrap-derived combined covariance matrix onto the naming
#' and ordering `nlmixr2est` uses for `fit$cov` (theta names as-is; diagonal
#' omega terms as `om.<eta>`; off-diagonal omega terms as
#' `cov.<eta_a>.<eta_b>`), so it can be installed via
#' `nlmixr2est::setCov()`'s `covList` mechanism.
#'
#' That `om.`/`cov.` naming convention is an undocumented internal of
#' `nlmixr2est` (`.foceiOmegaCovNames()`), and its column order is
#' method-dependent (FOCEI and SAEM order theta/omega blocks differently).
#' Rather than reimplementing the pairing rule, this maps bootstrap column
#' names onto whatever names `fit$cov` already has and reorders to match it
#' exactly. It never installs a guessed or partially-matched matrix: any
#' unmapped name, parameter-set mismatch, or non-positive-definite result
#' causes it to return `NULL` (with an informational message) instead.
#'
#' @param fit the nlmixr2 fit object
#' @param covBoot combined bootstrap covariance matrix, e.g.
#'   `bootSummary$omega$covMatrix` (theta columns plus non-zero omega
#'   columns named `eta.X`/`(eta.X,eta.Y)`)
#' @return the translated covariance matrix (dimnames identical to
#'   `fit$cov`), or `NULL` if the translation could not be done safely
#' @noRd
.bootstrapCovAsFitCov <- function(fit, covBoot) {
  fitCov <- fit$cov
  if (!is.matrix(fitCov) || is.null(dimnames(fitCov)[[1L]])) {
    cli::cli_inform(c(
      "i" = "No {.field fit$cov} is available; skipping {.fn setCov} registration of the bootstrap covariance."
    ))
    return(NULL)
  }
  if (!is.matrix(covBoot) || is.null(dimnames(covBoot)[[1L]])) {
    return(NULL)
  }
  fitNames <- dimnames(fitCov)[[1L]]
  bootNames <- dimnames(covBoot)[[1L]]

  mapped <- vapply(bootNames, function(nm) {
    if (nm %in% fitNames) {
      return(nm)
    }
    if (grepl("^\\(.*,.*\\)$", nm)) {
      etas <- strsplit(sub("^\\((.*)\\)$", "\\1", nm), ",", fixed = TRUE)[[
        1L
      ]]
      candidates <- c(
        paste0("cov.", etas[[1L]], ".", etas[[2L]]),
        paste0("cov.", etas[[2L]], ".", etas[[1L]])
      )
      hit <- candidates[candidates %in% fitNames]
      if (length(hit) > 0L) {
        return(hit[[1L]])
      }
      return(NA_character_)
    }
    omName <- paste0("om.", nm)
    if (omName %in% fitNames) {
      return(omName)
    }
    NA_character_
  }, character(1), USE.NAMES = FALSE)

  if (anyNA(mapped) || !setequal(mapped, fitNames)) {
    cli::cli_inform(c(
      "i" = "Bootstrap covariance parameters do not match {.field fit$cov} exactly; skipping {.fn setCov} registration."
    ))
    return(NULL)
  }

  covOut <- covBoot
  dimnames(covOut) <- list(mapped, mapped)
  covOut <- covOut[fitNames, fitNames, drop = FALSE]

  if (inherits(try(chol(covOut), silent = TRUE), "try-error")) {
    cli::cli_inform(c(
      "i" = "Bootstrap covariance is not positive definite; skipping {.fn setCov} registration."
    ))
    return(NULL)
  }

  covOut
}

#' Register a covariance matrix into `fit$env$covList` under `label`, so
#' `nlmixr2est::setCov(fit, label)` can switch to it later. Merges with any
#' existing `covList` rather than replacing it.
#'
#' @param fit the nlmixr2 fit object
#' @param label the `covList` key to register the matrix under
#' @param covMat the covariance matrix to register
#' @return invisible `NULL`
#' @noRd
.registerBootCovList <- function(fit, label, covMat) {
  existing <- if (exists("covList", envir = fit$env, inherits = FALSE)) {
    get("covList", envir = fit$env)
  } else {
    list()
  }
  existing[[label]] <- covMat
  assign("covList", existing, envir = fit$env)
  invisible(NULL)
}

#' Write bootstrap output files and print a console summary
#'
#' Writes bootstrap run artifacts to \code{outputDir}:
#' \describe{
#'   \item{\code{raw_results.csv}}{Canonical shared raw-results table with one
#'     reference row (\code{sample = 0}) plus one row per bootstrap replicate.}
#'   \item{\code{bootstrap_summary.txt}}{Human-readable summary including the
#'     persisted master seed, original parameter estimates, and bootstrap
#'     confidence intervals.}
#' }
#' Also prints a concise summary to the console.
#'
#' @param fit nlmixr2 fit object (already augmented with bootstrap results)
#' @param bootSummary result of \code{getBootstrapSummary()}
#' @param rawResults canonical bootstrap raw-results table
#' @param outputDir path to the permanent output directory
#' @param fitName model name string
#' @param nboot total number of bootstrap replicates requested
#' @param ci confidence interval level (e.g. 0.95)
#' @return invisible \code{NULL}
#' @noRd
.writeBootstrapOutput <- function(
  fit,
  bootSummary,
  rawResults,
  outputDir,
  fitName,
  nboot,
  ci
) {
  if (!dir.exists(outputDir)) {
    dir.create(outputDir, recursive = TRUE)
  }

  results_out <- nlmixr2utils::writeRawResults(rawResults, outputDir)
  results_df <- results_out$data
  csv_path <- results_out$csvPath
  sample_rows <- results_df$role == "sample"
  failed_rows <- sample_rows &
    !is.na(results_df$error_message) &
    nzchar(results_df$error_message)
  n_ok <- sum(sample_rows & !failed_rows)

  # -- 2. Random seed ----------------------------------------------------------
  boot_seed <- .bootstrapMasterSeed(outputDir)
  seed_preview <- if (is.null(boot_seed) || is.na(boot_seed)) {
    "(not recorded)"
  } else {
    as.character(boot_seed)
  }

  # -- 3. Parameter summary lines ---------------------------------------------
  par_names <- rownames(fit$parFixedDf)
  orig_est <- fit$parFixedDf$Estimate
  orig_bt <- fit$parFixedDf$`Back-transformed`
  boot_mean <- bootSummary$parFixedDf$mean[, 1]
  boot_se <- bootSummary$parFixedDf$stdDev[, 1]
  boot_lo <- bootSummary$parFixedDf$confLower[, 2] # back-transformed scale
  boot_hi <- bootSummary$parFixedDf$confUpper[, 2]

  par_summary_df <- data.frame(
    Parameter = par_names,
    Orig.Estimate = orig_est,
    Orig.BackTrans = orig_bt,
    Boot.Mean = boot_mean,
    Boot.SE = boot_se,
    Boot.CI.Lower = boot_lo,
    Boot.CI.Upper = boot_hi,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  colnames(par_summary_df) <- c(
    "Parameter",
    "Orig.Estimate",
    "Orig.Back-transformed",
    "Boot.Mean",
    "Boot.SE",
    sprintf("Boot.CI.Lower (%.0f%%)", ci * 100),
    sprintf("Boot.CI.Upper (%.0f%%)", ci * 100)
  )

  # -- 4. Omega diagonal summary -----------------------------------------------
  omega_mean <- round(diag(bootSummary$omega$mean), 4)
  omega_lo <- round(diag(bootSummary$omega$confLower), 4)
  omega_hi <- round(diag(bootSummary$omega$confUpper), 4)
  omega_df <- data.frame(
    Parameter = names(omega_mean),
    Boot.Mean = omega_mean,
    Boot.CI.Lower = omega_lo,
    Boot.CI.Upper = omega_hi,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  colnames(omega_df) <- c(
    "Parameter",
    "Boot.Mean",
    sprintf("Boot.CI.Lower (%.0f%%)", ci * 100),
    sprintf("Boot.CI.Upper (%.0f%%)", ci * 100)
  )

  # -- 5. Write bootstrap_summary.txt -----------------------------------------
  txt_path <- file.path(outputDir, "bootstrap_summary.txt")
  .w <- function(...) cat(..., file = txt_path, append = TRUE, sep = "")
  .ln <- function(...) .w(..., "\n")

  if (file.exists(txt_path)) {
    file.remove(txt_path)
  }

  .ln("Bootstrap Summary")
  .ln("=================")
  .ln()
  .ln(sprintf(
    "Run date            : %s",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  ))
  .ln(sprintf("Model               : %s", fitName))
  .ln(sprintf(
    "Estimation method   : %s",
    tryCatch(fit$est, error = function(e) "unknown")
  ))
  .ln(sprintf("Total replicates    : %d", nboot))
  .ln(sprintf("Successful          : %d", n_ok))
  .ln(sprintf("Failed              : %d", nboot - n_ok))
  .ln(sprintf("Confidence interval : %.0f%%", ci * 100))
  .ln(sprintf("Output directory    : %s", outputDir))
  .ln()
  .ln("Persisted master seed")
  .ln(sprintf("  Seed        : %s", seed_preview))
  .ln("  (saved in boot_seed.rds)")
  .ln()
  .ln(strrep("-", 78))
  .ln("Fixed-effect parameter summary")
  .ln(strrep("-", 78))
  .ln(paste(
    utils::capture.output(print(par_summary_df, row.names = FALSE)),
    collapse = "\n"
  ))
  .ln()
  .ln(strrep("-", 78))
  .ln(sprintf("Omega diagonal (BSV variances) - %.0f%% CI", ci * 100))
  .ln(strrep("-", 78))
  .ln(paste(
    utils::capture.output(print(omega_df, row.names = FALSE)),
    collapse = "\n"
  ))

  # -- 6. Console summary -----------------------------------------------------
  cli::cli_rule(left = "Bootstrap output")
  cli::cli_inform(c("i" = "Output directory  : {outputDir}"))
  cli::cli_inform(c(
    "i" = "Results table     : raw_results.csv ({n_ok} successful sample fit{?s})"
  ))
  cli::cli_inform(c("i" = "Summary file      : bootstrap_summary.txt"))
  cli::cli_rule(left = "Parameter summary")
  cli::cli_inform(c(
    "i" = "Fixed effects ({sprintf('%.0f', ci * 100)}% CI, back-transformed scale):"
  ))
  print(
    par_summary_df[, c(
      "Parameter",
      "Orig.Back-transformed",
      sprintf("Boot.CI.Lower (%.0f%%)", ci * 100),
      sprintf("Boot.CI.Upper (%.0f%%)", ci * 100)
    )],
    row.names = FALSE
  )
  cli::cli_rule()

  invisible(list(seed = boot_seed, results = results_df))
}

#' Bootstrap nlmixr2 fit
#'
#' Bootstrap input dataset and rerun the model to get confidence bounds and aggregated parameters
#'
#' @param fit the nlmixr2 fit object
#' @param nboot an integer giving the number of bootstrapped models to
#'   be fit; default value is 200
#' @param nSampIndiv an integer specifying the number of samples in
#'   each bootstrapped sample; default is the number of unique
#'   subjects in the original dataset
#' @param stratVar Variable in the original dataset to stratify on;
#'   This is useful to distinguish between sparse and full sampling
#'   and other features you may wish to keep distinct in your
#'   bootstrap
#' @param pvalues a vector of pvalues indicating the probability of
#'   each subject to get selected; default value is NULL implying that
#'   probability of each subject is the same
#' @param restart a boolean that indicates if a previous session has
#'   to be restarted; default value is FALSE
#' @param fitName Optional fit label used for automatic output-directory names
#'   and canonical raw-results metadata. When `NULL` (default), the label is
#'   derived from the expression supplied to `fit`.
#' @param stdErrType This gives the standard error type for the
#'   updated standard errors; The current possibilities are: `"perc"`
#'   which gives the standard errors by percentiles (default), `"sd"`
#'   which gives the standard errors by the using the normal
#'   approximation of the mean with standard devaition, or `"se"`
#'   which uses the normal approximation with standard errors
#'   calculated with `nSampIndiv`
#' @param ci Confidence interval level to calculate.  Default is 0.95
#'   for a 95 percent confidence interval
#' @param plotHist logical; if `TRUE`, also compute the data for the
#'   \eqn{\Delta}OFV diagnostic drawn by [bootstrapPlot()]: the objective
#'   function of the original data is evaluated (`est = "posthoc"`) at each
#'   successful replicate's estimates and compared with its value at the
#'   original estimates.  The evaluations are cached in a `posthoc_cache/`
#'   subdirectory of `outputDir`, so they are not repeated when the run is
#'   resumed or extended.  Default `FALSE`; [bootstrapPlot()] computes the
#'   same data on demand if it is missing.
#' @param outputDir character; path of the subdirectory used to store all
#'   bootstrap cache files and output tables.  When \code{NULL} (default), the
#'   name is derived automatically as \code{<fitName>_boot_<N>} where \code{N}
#'   is one greater than the number of existing \code{<fitName>_boot_*}
#'   directories in the current working directory (so repeated runs produce
#'   \code{fit_boot_1}, \code{fit_boot_2}, ...).  When \code{restart = FALSE}
#'   and a prior numbered directory exists, the most recently numbered directory
#'   is reused for resuming.  Providing a path explicitly overrides the
#'   automatic scheme.
#'
#' @param updateFit logical; if \code{TRUE} (default) the bootstrap results are
#'   stored on the original \code{fit} object as a single new \code{$bootstrap}
#'   list element without modifying any pre-existing slots.  The list contains:
#'   \code{summary} (augmented \code{parFixedDf}), \code{omegaSummary},
#'   \code{covMatrix}, \code{corMatrix}, \code{bias} (list with
#'   \code{parFixed} and \code{omega} elements), \code{nboot}, \code{ci},
#'   \code{outputDir}, \code{fitName}, \code{timestamp} and, when
#'   \code{plotHist = TRUE}, \code{plotData} (the data drawn by
#'   [bootstrapPlot()]).  When there are enough
#'   replicates for a well-conditioned covariance estimate relative to the
#'   number of estimated parameters, the combined bootstrap covariance is
#'   also registered under \code{fit$env$covList[["boot<nboot>"]]} so
#'   \code{nlmixr2est::setCov(fit, "boot<nboot>")} can switch the fit's
#'   active covariance to it; when it cannot be registered safely (too few
#'   replicates, or a fit with no covariance to align against), this is
#'   skipped with an informational message rather than failing the run. Set
#'   \code{updateFit = FALSE} to leave \code{fit} completely unchanged.
#'
#' @param returnType this describes the return type
#'
#' - `model` this is the default and returns an updated model boostrapped
#'   confidence intervals and standard errors updated in the estimates.
#'
#' - `fitList` this returns the list of the full fits from the bootstrap.
#'
#' - `modelList` this returns the model list (which abbreviates the
#'    parameters and messages) used for the bootstrap summary
#'    statistics.
#'
#' @param workers integer or \code{NULL}; number of parallel workers to use
#'   when fitting bootstrap replicates.  When \code{NULL} (default), the
#'   current \code{future} plan is used unchanged.  A positive integer
#'   temporarily switches to a \code{multisession} plan with that many workers
#'   for the duration of the bootstrap run.
#'
#' @param rxThreads integer, \code{"auto"}, or \code{NULL}; number of rxode2
#'   OpenMP threads to use per worker while fitting bootstrap replicates.
#'   When \code{NULL} (default), the current \code{rxode2::getRxThreads()}
#'   value is used and applied consistently to every worker.  \code{"auto"}
#'   divides the total core count evenly across the effective number of
#'   workers.  Whenever more than one worker is involved, \code{workers *
#'   rxThreads} must not exceed the machine's core count --
#'   \code{runBootstrap()} aborts with an explanatory error before any
#'   fitting starts if it would, since each parallel worker is a separate
#'   process that runs its own independent rxode2 thread pool.  A single
#'   worker is never subject to this check.  Note this means an existing
#'   \code{workers > 1} or \code{workers = "auto"} call that does not also
#'   set \code{rxThreads} may now abort where it previously ran silently
#'   oversubscribed; set \code{rxThreads} explicitly (e.g. \code{rxThreads =
#'   1}) to restore the prior behavior.
#'
#' @author Vipul Mann, Matthew Fidler
#' @return A named list with elements:
#' \describe{
#'   \item{\code{seed}}{Integer: persisted bootstrap master seed (also saved as
#'     \file{boot_seed.rds} in \code{outputDir}).}
#'   \item{\code{results}}{Data frame: canonical shared raw-results rows for the
#'     reference fit plus all bootstrap replicates (also written as
#'     \file{raw_results.csv}).}
#'   \item{\code{summary}}{Data frame: original \code{parFixedDf} augmented
#'     with columns \code{Bootstrap Estimate}, \code{Bootstrap SE},
#'     \code{Bootstrap \%RSE}, \code{Bootstrap CI Lower},
#'     \code{Bootstrap CI Upper}, and \code{Bootstrap Back-transformed}.}
#'   \item{\code{model}}{Character: the \code{fitName} used for the run.}
#'   \item{\code{outputDir}}{Character: absolute path to the output directory
#'     containing all cache files and result tables.}
#'   \item{\code{timestamp}}{POSIXct: date-time when the function returned.}
#'   \item{\code{plotData}}{List with the \eqn{\Delta}OFV diagnostic data
#'     used by [bootstrapPlot()] when \code{plotHist = TRUE}, otherwise
#'     \code{NULL}.}
#' }
#' When \code{updateFit = TRUE}, the same bootstrap results are also attached to
#' the original \code{fit} object as \code{fit$bootstrap}.
#' @export
#' @examples
#' \dontrun{
#'
#' one.cmt <- function() {
#'   ini({
#'     tka <- 0.45
#'     label("Ka")
#'     tcl <- 1
#'     label("Cl")
#'     tv <- 3.45
#'     label("V")
#'     eta.ka ~ 0.6
#'     eta.cl ~ 0.3
#'     eta.v ~ 0.1
#'     add.sd <- 0.7
#'   })
#'   model({
#'     ka <- exp(tka + eta.ka)
#'     cl <- exp(tcl + eta.cl)
#'     v <- exp(tv + eta.v)
#'     linCmt() ~ add(add.sd)
#'   })
#' }
#'
#' fit <- nlmixr2utils::nlmixr2(
#'   one.cmt,
#'   nlmixr2data::theo_sd,
#'   est = "saem",
#'   control = list(print = 0)
#' )
#'
#' withr::with_tempdir({ # Run example in temp dir
#'
#'   runBootstrap(fit, nboot = 5, restart = TRUE) # overwrites any of the existing data or model files
#'   runBootstrap(fit, nboot = 7) # resumes fitting using the stored data and model files
#'
#'   # Note this resumes because the total number of bootstrap samples is not 10
#'
#'   runBootstrap(fit, nboot = 10)
#'
#'   # The bootstrap standard errors and covariance/correlation matrices are
#'   # attached to `fit` for later use (this does not change `fit$cov`,
#'   # which remains whatever covariance the original fit used):
#'   fit$bootstrap$summary
#'   fit$bootstrap$covMatrix
#'   fit$bootstrap$corMatrix
#'
#'   # With enough replicates for a well-conditioned covariance estimate,
#'   # the bootstrap covariance is also registered so the fit's active
#'   # covariance can be switched to it:
#'   if ("boot10" %in% names(fit$env$covList)) {
#'     nlmixr2est::setCov(fit, "boot10")
#'   }
#'
#'   # You may also do a chi-square diagnostic plot check for the bootstrap with
#'   bootstrapPlot(fit)
#' })
#' }
runBootstrap <- function(
  fit,
  nboot = 200,
  nSampIndiv,
  stratVar,
  stdErrType = c("perc", "sd", "se"),
  ci = 0.95,
  pvalues = NULL,
  restart = FALSE,
  plotHist = FALSE,
  fitName = NULL,
  outputDir = NULL,
  updateFit = TRUE,
  returnType = c("model", "fitList", "modelList"),
  workers = NULL,
  rxThreads = NULL
) {
  stdErrType <- match.arg(stdErrType)
  returnType <- match.arg(returnType)
  checkmate::assertNumeric(
    ci,
    lower = 0,
    upper = 1,
    len = 1,
    any.missing = FALSE,
    null.ok = FALSE
  )

  if (missing(stratVar)) {
    performStrat <- FALSE
  } else {
    if (!(stratVar %in% colnames(nlme::getData(fit)))) {
      cli::cli_alert_danger("{stratVar} not in data")
      stop("aborting ...stratifying variable not in data", call. = FALSE)
    }
    performStrat <- TRUE
  }
  if (is.null(fitName)) {
    fitName <- nlmixr2utils::deriveFitName(substitute(fit))
  }

  if (performStrat) {
    resBootstrap <-
      modelBootstrap(
        fit,
        nboot = nboot,
        nSampIndiv = nSampIndiv,
        stratVar = stratVar,
        pvalues = pvalues,
        restart = restart,
        fitName = fitName,
        outputDir = outputDir,
        workers = workers,
        rxThreads = rxThreads
      ) # multiple models

    modelsList <- resBootstrap[[1]]
    fitList <- resBootstrap[[2]]
  } else {
    resBootstrap <-
      modelBootstrap(
        fit,
        nboot = nboot,
        nSampIndiv = nSampIndiv,
        pvalues = pvalues,
        restart = restart,
        fitName = fitName,
        outputDir = outputDir,
        workers = workers,
        rxThreads = rxThreads
      ) # multiple models
    modelsList <- resBootstrap[[1]]
    fitList <- resBootstrap[[2]]
  }

  if (returnType == "fitList") {
    return(fitList)
  } else if (returnType == "modelList") {
    return(modelsList)
  }

  bootSummary <-
    getBootstrapSummary(
      modelsList,
      ci = ci,
      stdErrType = stdErrType,
      nSampIndiv = resBootstrap$nSampIndiv
    ) # aggregate values/summary

  nrws <- nrow(bootSummary$parFixedDf$mean)

  # Build summary data frame: original parFixedDf + Bootstrap columns
  summaryDf <- fit$parFixedDf

  estEst <- unname(bootSummary$parFixedDf$mean[seq_len(nrws), 1])
  seBoot <- unname(bootSummary$parFixedDf$stdDev[seq_len(nrws), 1])
  cLowerBT <- unname(bootSummary$parFixedDf$confLower[seq_len(nrws), 2])
  cUpperBT <- unname(bootSummary$parFixedDf$confUpper[seq_len(nrws), 2])
  estBT <- unname(bootSummary$parFixedDf$mean[seq_len(nrws), 2])

  summaryDf["Bootstrap Estimate"] <- estEst
  summaryDf["Bootstrap SE"] <- seBoot
  summaryDf["Bootstrap %RSE"] <- seBoot / estEst * 100
  summaryDf["Bootstrap CI Lower"] <- cLowerBT
  summaryDf["Bootstrap CI Upper"] <- cUpperBT
  summaryDf["Bootstrap Back-transformed"] <- estBT

  # -- Write permanent output files and print console summary -----------------
  out <- .writeBootstrapOutput(
    fit = fit,
    bootSummary = bootSummary,
    rawResults = resBootstrap$rawResults,
    outputDir = resBootstrap$outputDir,
    fitName = fitName,
    nboot = nboot,
    ci = ci
  )

  abs_output_dir <- normalizePath(resBootstrap$outputDir, mustWork = FALSE)

  # -- Optional Delta-OFV diagnostic data for bootstrapPlot() -----------------
  plotData <- NULL
  if (isTRUE(plotHist)) {
    plotData <- .bootstrapDeltaOfvData(
      fit,
      fitKeys = resBootstrap$fitKeys,
      outputDir = resBootstrap$outputDir,
      nboot = nboot,
      workers = workers,
      rxThreads = rxThreads
    )
  }

  # -- Optionally attach results to the original fit object -------------------
  # A single new $bootstrap slot is added; no pre-existing slot is modified.
  if (updateFit) {
    bias_par <- abs(
      data.frame(
        "Estimate" = fit$parFixedDf$Estimate,
        "Back-transformed" = fit$parFixedDf$`Back-transformed`,
        check.names = FALSE
      ) -
        bootSummary$parFixedDf$mean
    )
    bias_omega <- abs(fit$omega - bootSummary$omega$mean)

    assign(
      "bootstrap",
      list(
        summary = summaryDf,
        omegaSummary = bootSummary$omega,
        covMatrix = bootSummary$omega$covMatrix,
        corMatrix = bootSummary$omega$corMatrix,
        bias = list(parFixed = bias_par, omega = bias_omega),
        nboot = nboot,
        ci = ci,
        outputDir = abs_output_dir,
        fitName = fitName,
        timestamp = Sys.time(),
        plotData = plotData
      ),
      envir = fit$env
    )

    # -- Best-effort: register the bootstrap covariance so setCov(fit,
    # "bootN") can switch to it. This relies on undocumented nlmixr2est
    # naming internals, so any failure degrades to an informational
    # message rather than interrupting the bootstrap run.
    tryCatch(
      {
        bootCov <- .bootstrapCovAsFitCov(fit, bootSummary$omega$covMatrix)
        if (!is.null(bootCov)) {
          .registerBootCovList(fit, paste0("boot", nboot), bootCov)
        }
      },
      error = function(e) {
        cli::cli_inform(c(
          "i" = "Could not register the bootstrap covariance for {.fn setCov}: {conditionMessage(e)}"
        ))
      }
    )
  }

  list(
    seed = out$seed,
    results = out$results,
    summary = summaryDf,
    model = fitName,
    outputDir = abs_output_dir,
    timestamp = Sys.time(),
    plotData = plotData
  )
}

#' Perform bootstrap-sampling from a given dataframe
#'
#' @param data the original dataframe object to sample from for bootstrapping
#'
#' @param nsamp an integer specifying the number of samples in each
#'   bootstrapped sample; default is the number of unique subjects in
#'   the original dataset
#'
#' @param uid_colname a string representing the unique ID of each
#'   subject in the data; default values is 'ID'
#'
#' @param pvalues a vector of pvalues indicating the probability of
#'   each subject to get selected; default value is NULL implying that
#'   probability of each subject is the same
#' @param performStrat logical; if `TRUE`, resample separately within each
#'   stratum defined by `stratVar`.
#' @param stratVar character; name of the stratification column used when
#'   `performStrat = TRUE`.
#'
#' @return returns a bootstrap sampled dataframe object
#' @author Vipul Mann, Matthew Fidler
#'
#' @examples
#' d <- data.frame(ID = rep(1:4, each = 2), DV = c(10, 12, 9, 11, 13, 12, 8, 9))
#' sampling(d)
#' sampling(d, 3L)
#' @export
sampling <- function(
  data,
  nsamp = NULL,
  uid_colname,
  pvalues = NULL,
  performStrat = FALSE,
  stratVar
) {
  checkmate::assertDataFrame(data)
  if (missing(uid_colname)) {
    uid_colname <- .idColumn(data)
  } else {
    checkmate::assertCharacter(uid_colname)
  }

  if (is.null(nsamp)) {
    nsamp <- length(unique(data[, uid_colname]))
  } else {
    checkmate::assertIntegerish(nsamp, len = 1, any.missing = FALSE, lower = 2)
  }

  if (performStrat && missing(stratVar)) {
    print("stratVar is required for stratifying")
    stop("aborting... stratVar not specified", call. = FALSE)
  }

  checkmate::assertIntegerish(nsamp, lower = 2, len = 1, any.missing = FALSE)

  if (performStrat) {
    stratLevels <-
      as.character(unique(data[, stratVar])) # char to access freq. values

    dataSubsets <- lapply(stratLevels, function(x) {
      data[data[, stratVar] == x, ]
    })

    names(dataSubsets) <- stratLevels

    tab <- table(data[stratVar])
    nTab <- sum(tab)

    sampledDataSubsets <- lapply(names(dataSubsets), function(x) {
      dat <- dataSubsets[[x]]

      uids <- unique(dat[, uid_colname])
      uids_samp <- sample(
        uids,
        size = ceiling(nsamp * unname(tab[x]) / nTab),
        replace = TRUE,
        prob = pvalues
      )

      # populate dataframe based on sampled uids
      .env <- environment()
      .env$new_id <- 1
      do.call(
        rbind,
        lapply(uids_samp, function(u) {
          data_slice <- dat[dat[, uid_colname] == u, ]
          data_slice[uid_colname] <-
            .env$new_id # assign a new ID to the sliced dataframe
          .env$new_id <- .env$new_id + 1
          data_slice
        })
      )
    })
    do.call("rbind", sampledDataSubsets)
  } else {
    uids <- unique(data[, uid_colname])
    uids_samp <-
      sample(
        uids,
        size = nsamp,
        replace = TRUE,
        prob = pvalues
      )

    # populate dataframe based on sampled uids
    .env <- environment()
    .env$new_id <- 1

    do.call(
      rbind,
      lapply(uids_samp, function(u) {
        data_slice <- data[data[, uid_colname] == u, ]
        data_slice[uid_colname] <-
          .env$new_id # assign a new ID to the sliced dataframe
        .env$new_id <- .env$new_id + 1
        data_slice
      })
    )
  }
}

#' Fitting multiple bootstrapped models without aggregaion; called by the function runBootstrap()
#'
#' @param fit the nlmixr2 fit object
#' @param nboot an integer giving the number of bootstrapped models to be fit; default value is 100
#' @param nSampIndiv an integer specifying the number of samples in each bootstrapped sample; default is the
#'   number of unique subjects in the original dataset
#' @param pvalues a vector of pvalues indicating the probability of each subject to get selected; default value
#'   is NULL implying that probability of each subject is the same
#' @param restart a boolean that indicates if a previous session has to be restarted; default value is FALSE
#'
#' @return a list of lists containing the different attributed of the fit object for each of the bootstrapped models
#' @author Vipul Mann, Matthew Fidler
#' @examples
#' modelBootstrap(fit)
#' modelBootstrap(fit, 5)
#' modelBootstrap(fit, 5, 20)
#' @noRd
modelBootstrap <- function(
  fit,
  nboot = 100,
  nSampIndiv = NULL,
  stratVar,
  pvalues = NULL,
  restart = FALSE,
  fitName = "fit",
  outputDir = NULL,
  workers = NULL,
  rxThreads = NULL
) {
  nlmixr2est::assertNlmixrFit(fit)
  if (is.null(fitName)) {
    fitName <- nlmixr2utils::deriveFitName(substitute(fit))
  }
  if (missing(stratVar)) {
    performStrat <- FALSE
    stratVar <- NULL
  } else {
    performStrat <- TRUE
  }

  data <- nlme::getData(fit)

  uidCol <- .idColumn(data)

  checkmate::assertIntegerish(nboot, len = 1, any.missing = FALSE, lower = 1)

  if (missing(nSampIndiv)) {
    nSampIndiv <- length(unique(data[, uidCol]))
  } else {
    checkmate::assertIntegerish(
      nSampIndiv,
      len = 1,
      any.missing = FALSE,
      lower = 2
    )
  }

  ui <- fit$finalUiEnv
  fitMeth <- getFitMethod(fit)

  bootData <- vector(mode = "list", length = nboot)
  run_dir <- nlmixr2utils::resolveRunDir(
    "boot",
    fitName,
    restart,
    outputDir = outputDir
  )
  output_dir <- run_dir$path
  if (identical(run_dir$mode, "overwrite") && dir.exists(output_dir)) {
    unlink(output_dir, recursive = TRUE, force = TRUE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  master_seed <- nlmixr2utils::withRunSeed(output_dir, prefix = "boot")
  data_cache <- nlmixr2utils::taskCache(output_dir, "boot_data")
  model_cache <- nlmixr2utils::taskCache(output_dir, "models")
  fit_cache <- nlmixr2utils::taskCache(output_dir, "fits")

  all_keys <- as.character(seq_len(nboot))
  completed_keys <- intersect(
    intersect(all_keys, model_cache$keys()),
    intersect(all_keys, fit_cache$keys())
  )
  pending_indices <- as.integer(
    nlmixr2utils::pendingTasks(all_keys, completed_keys)
  )
  completed_indices <- as.integer(completed_keys)

  # -- Startup banner ---------------------------------------------------------
  effective_rx_threads <- nlmixr2utils::resolveRxThreads(workers, rxThreads)
  worker_desc <- if (is.null(workers)) {
    # nolint: object_usage_linter.
    n_ambient <- nlmixr2utils::.resolveEffectiveWorkers(workers)
    if (n_ambient <= 1L) {
      "sequential (using current future::plan())"
    } else {
      paste0("parallel (ambient future::plan(), ", n_ambient, " workers)")
    }
  } else if (identical(workers, "auto")) {
    if (requireNamespace("future", quietly = TRUE)) {
      paste0("parallel, auto (", future::availableCores(omit = 1L), " workers)")
    } else {
      "sequential (future not available)"
    }
  } else if (identical(as.integer(workers), 1L)) {
    "sequential (workers = 1)"
  } else {
    paste0("parallel (", workers, " workers)")
  }
  resume_note <- if (length(completed_indices) > 0L) {
    paste0(" (resuming; ", length(completed_indices), " already done)")
  } else {
    ""
  }

  cli::cli_rule(left = "Bootstrap")
  cli::cli_inform(c(
    "i" = "Model             : {fitName}",
    "i" = "Estimation method : {fitMeth}",
    "i" = "Total replicates  : {nboot}{resume_note}",
    "i" = "Pending replicates: {length(pending_indices)}",
    "i" = "Subjects / sample : {nSampIndiv}",
    "i" = "Stratification    : {if (performStrat) paste0('yes (', stratVar, ')') else 'no'}",
    "i" = "Execution         : {worker_desc}",
    "i" = "rxode2 threads    : {effective_rx_threads} per worker",
    "i" = "Run directory     : {output_dir}"
  ))
  cli::cli_rule()

  # get control settings for the 'fit' object and save computation effort by not computing the tables
  .ctl <- nlmixr2utils::setQuietFastControl(fit$control)

  if (length(pending_indices) > 0L) {
    nlmixr2utils::.withWorkerPlan(workers, rxThreads = effective_rx_threads, {
      nlmixr2utils::.plap(
        pending_indices,
        function(orig_idx) {
          key <- as.character(orig_idx)
          boot_data <- if (data_cache$has(key)) {
            data_cache$get(key)
          } else {
            sampled_data <- nlmixr2utils::withRunSeed(
              output_dir,
              key = paste0("bootstrap-data-", key),
              prefix = "boot",
              expr = sampling(
                data,
                nsamp = nSampIndiv,
                uid_colname = uidCol,
                pvalues = pvalues,
                performStrat = performStrat,
                stratVar = stratVar
              )
            )
            data_cache$put(key, sampled_data)
            sampled_data
          }
          bootData[[orig_idx]] <<- boot_data
          n_subj <- length(unique(boot_data[[uidCol]]))
          cli::cli_rule(left = paste0("Replicate ", orig_idx, "/", nboot))
          cli::cli_inform(c(
            ">" = "Replicate {orig_idx}/{nboot} | method: {fitMeth} | {nrow(boot_data)} rows, {n_subj} subjects"
          ))

          fit_result <- tryCatch(
            {
              fit_r <- suppressWarnings(nlmixr2est::nlmixr2(
                ui,
                boot_data,
                est = fitMeth,
                control = .ctl
              ))

              list(
                model = .bootstrapRecord(
                  success = TRUE,
                  value = .bootstrapModelValue(fit_r)
                ),
                fit = .bootstrapRecord(success = TRUE, value = fit_r)
              )
            },
            error = function(error_message) {
              cli::cli_warn(c(
                "!" = "Replicate {orig_idx} failed to fit.",
                "i" = "{conditionMessage(error_message)}"
              ))
              list(
                model = .bootstrapRecord(
                  success = FALSE,
                  error = conditionMessage(error_message)
                ),
                fit = .bootstrapRecord(
                  success = FALSE,
                  error = conditionMessage(error_message)
                )
              )
            }
          )

          model_cache$put(key, fit_result$model)
          fit_cache$put(key, fit_result$fit)
          invisible(NULL)
        },
        rxThreads = effective_rx_threads,
        .label = function(orig_idx) {
          paste0("replicate ", orig_idx, "/", nboot)
        }
      )
    })
  }

  fit_records <- lapply(all_keys, fit_cache$get)
  model_records <- lapply(all_keys, model_cache$get)
  n_failed <- sum(
    !vapply(fit_records, function(x) isTRUE(x$success), logical(1))
  )
  # Completion summary
  n_ok <- nboot - n_failed
  cli::cli_rule(left = "Bootstrap complete")
  if (n_failed == 0L) {
    cli::cli_inform(c(
      "v" = "All {nboot} replicates fitted successfully.",
      "i" = "Results saved to: {output_dir}"
    ))
  } else {
    cli::cli_warn(c(
      "!" = "{n_failed} of {nboot} bootstrap replicate(s) failed to fit.",
      "i" = "Failed replicates are stored as {.code NA} in the output."
    ))
    cli::cli_inform(c(
      "i" = "{n_ok}/{nboot} replicates succeeded.",
      "i" = "Results saved to: {output_dir}"
    ))
  }
  cli::cli_rule()

  modelsEnsemble <- .bootstrapSuccessfulValues(model_records)
  fitEnsemble <- .bootstrapSuccessfulValues(fit_records)
  raw_results <- .bootstrapRawResults(fit, fitName, fit_records, nboot = nboot)
  nlmixr2utils::writeRawResults(raw_results, output_dir)

  list(
    modelsEnsemble,
    fitEnsemble,
    rawResults = raw_results,
    outputDir = output_dir,
    seed = master_seed,
    nSampIndiv = nSampIndiv,
    fitKeys = .bootstrapSuccessfulKeys(fit_records, all_keys)
  )
}

# Replicate keys (character) of the successfully fitted replicates, in the
# same order as `.bootstrapSuccessfulValues()` returns their values.
.bootstrapSuccessfulKeys <- function(records, keys) {
  ok <- vapply(records, function(record) isTRUE(record$success), logical(1))
  keys[ok]
}

#' Get the nlmixr2 method used for fitting the model
#'
#' @param fit the nlmixr2 fit object
#'
#' @return returns a string representing the method used by nlmixr2 for fitting the given model
#'
#' @author Vipul Mann, Matthew Fidler
#' @examples
#' getFitMethod(fit)
#' @noRd
getFitMethod <- function(fit) {
  if (!(inherits(fit, "nlmixr2FitCore"))) {
    stop("'fit' needs to be a nlmixr2 fit", call. = FALSE)
  }
  fit$est
}

#' Extract all the relevant variables from a set of bootstrapped models
#'
#' @param fitlist a list of lists containing information on the multiple bootstrapped models;
#'   similar to the output of modelsBootstrap() function
#' @param id a character representing the variable of interest: OBJF, AIC, omega, parFixedDf, method, message, warnings
#'
#' @return returns a vector or list across of the variable of interest from all the fits/bootstrapped models
#'
#' @author Vipul Mann, Matthew Fidler
#' @examples
#' extractVars(fitlist, 1) # returns a vector of OBJF values
#' extractVars(fitlist, 4) # returns a list of dataframes containing parFixedDf values
#' @noRd
extractVars <- function(fitlist, id = "method") {
  if (id == "method") {
    # no lapply for 'method'
    unlist(unname(fitlist[[1]][id]))
  } else {
    # if id not equal to 'method'
    res <- lapply(fitlist, function(x) {
      x[[id]]
    })

    if (
      !(id == "omega" ||
        id == "parFixedDf")
    ) {
      # check if all message strings are empty
      if (id == "message") {
        if (all(unlist(res) == "")) {
          ""
        } else {
          # if non-empty 'message'
          unlist(res)
        }
      } else {
        # if id does not equal 'message'
        unlist(res)
      }
    } else {
      # if id equals 'omega' or 'parFixedDf
      res
    }
  }
}

#' Summarize the bootstrapped fits/models
#'
#' @param fitList a list of lists containing information on the multiple bootstrapped models;
#'   similar to the output of modelsBootstrap() function
#' @param nSampIndiv number of subjects sampled per bootstrap replicate; only
#'   required when `stdErrType = "se"`, where it is used to convert the
#'   bootstrap standard deviation into a standard error of the mean
#'   (`sd / sqrt(nSampIndiv)`).
#' @return returns aggregated quantities (mean, median, standard deviation, and variance)
#'   as a list for all the quantities
#' @author Vipul Mann, Matthew Fidler
#' @inheritParams runBootstrap
#' @examples
#' getBootstrapSummary(fitlist)
#' @noRd
getBootstrapSummary <- function(
  fitList,
  ci = 0.95,
  stdErrType = "perc",
  nSampIndiv = NULL
) {
  checkmate::assertNumeric(
    ci,
    len = 1,
    lower = 0,
    upper = 1,
    any.missing = FALSE,
    null.ok = FALSE
  )
  if (identical(stdErrType, "se")) {
    checkmate::assertCount(
      nSampIndiv,
      positive = TRUE,
      .var.name = "nSampIndiv"
    )
  }

  quantLevels <-
    c(0.5, (1 - ci) / 2, 1 - (1 - ci) / 2) # median, (1-ci)/2, 1-(1-ci)/2

  varIds <-
    names(fitList[[1]]) # number of different variables present in fitlist
  summaryList <- lapply(varIds, function(id) {
    if (id == "omega") {
      # omega estimates
      omegaMatlist <- extractVars(fitList, id)
      varVec <- simplify2array(omegaMatlist)
      mn <- apply(varVec, 1:2, mean, na.rm = TRUE)
      sd <- apply(varVec, 1:2, sd, na.rm = TRUE)

      quants <- apply(varVec, 1:2, function(x) {
        unname(quantile(x, quantLevels, na.rm = TRUE))
      })
      median <- quants[1, , ]
      confLower <- quants[2, , ]
      confUpper <- quants[3, , ]

      if (stdErrType != "perc") {
        normSe <- if (identical(stdErrType, "se")) sd / sqrt(nSampIndiv) else sd
        confLower <- mn + qnorm(quantLevels[[2]]) * normSe
        confUpper <- mn + qnorm(quantLevels[[3]]) * normSe
      }

      # computing the covariance and correlation matrices
      # =======================================================
      parFixedlist <- extractVars(fitList, id = "parFixedDf")
      parFixedlistVec <- lapply(parFixedlist, function(x) {
        ret <- x$Estimate
        if (is.null(names(ret))) {
          ret <- stats::setNames(ret, rownames(x))
        }
        ret
      })
      parFixedlistVec <- do.call("rbind", parFixedlistVec)

      omgVecBoot <- list()
      omegaIdx <- seq_along(omegaMatlist)

      omgVecBoot <- lapply(omegaIdx, function(idx) {
        omgMat <- omegaMatlist[[idx]]
        omgVec <- omgMat[lower.tri(omgMat, TRUE)]
        omgVecBoot[[idx]] <- omgVec
      })
      omgVecBoot <- do.call("rbind", omgVecBoot)

      idxName <- 1
      namesList <- list()
      for (nam1 in colnames(omegaMatlist[[1]])) {
        for (nam2 in colnames(omegaMatlist[[1]])) {
          if (nam1 == nam2) {
            if (!(nam1 %in% namesList)) {
              namesList[idxName] <- nam1
              idxName <- idxName + 1
            }
          } else {
            nam <- paste0("(", nam1, ",", nam2, ")")
            namRev <- paste0("(", nam2, ",", nam1, ")")
            if (!(nam %in% namesList | namRev %in% namesList)) {
              namesList[idxName] <- nam
              idxName <- idxName + 1
            }
          }
        }
      }
      colnames(omgVecBoot) <- namesList

      .w <- which(vapply(
        namesList,
        function(x) {
          !all(omgVecBoot[, x] == 0)
        },
        logical(1),
        USE.NAMES = FALSE
      ))
      omgVecBoot <- omgVecBoot[, .w]

      parFixedOmegaCombined <- cbind(parFixedlistVec, omgVecBoot)

      covMatrix <- cov(parFixedOmegaCombined)
      w <- which(diag(covMatrix) == 0)
      if (length(w) > 0) {
        d <- dim(covMatrix)[1]
        corMatrix <- matrix(rep(0, d * d), d, d)
        corMatrix[-w, -w] <- cov2cor(covMatrix[-w, -w])
      } else {
        corMatrix <- cov2cor(covMatrix)
      }
      diag(corMatrix) <- sqrt(diag(covMatrix))
      dimnames(corMatrix) <- dimnames(covMatrix)
      lst <- list(
        # nolint: object_usage_linter.
        mean = mn,
        median = median,
        stdDev = sd,
        confLower = confLower,
        confUpper = confUpper,
        covMatrix = covMatrix,
        corMatrix = corMatrix
      )
    } else if (id == "parFixedDf") {
      # parameter estimates (dataframe)
      varVec <- extractVars(fitList, id)
      mn <-
        apply(
          simplify2array(lapply(varVec, as.matrix)),
          1:2,
          mean,
          na.rm = TRUE
        )
      sd <-
        apply(simplify2array(lapply(varVec, as.matrix)), 1:2, sd, na.rm = TRUE)

      quants <-
        apply(simplify2array(lapply(varVec, as.matrix)), 1:2, function(x) {
          unname(quantile(x, quantLevels, na.rm = TRUE))
        })

      median <- quants[1, , ]
      confLower <- quants[2, , ]
      confUpper <- quants[3, , ]

      if (stdErrType != "perc") {
        normSe <- if (identical(stdErrType, "se")) sd / sqrt(nSampIndiv) else sd
        confLower <- mn + qnorm(quantLevels[[2]]) * normSe
        confUpper <- mn + qnorm(quantLevels[[3]]) * normSe
      }

      lst <- list(
        # nolint: object_usage_linter.
        mean = mn,
        median = median,
        stdDev = sd,
        confLower = confLower,
        confUpper = confUpper
      )
    } else {
      # if id equals method, message, or warning
      extractVars(fitList, id)
    }
  })

  names(summaryList) <- varIds
  summaryList$nboot <- length(fitList)
  summaryList$warnings <- unique(summaryList$warnings)
  summaryList$message <- unique(summaryList$message)
  class(summaryList) <- "nlmixr2BootstrapSummary"
  summaryList
}

#' @export
print.nlmixr2BootstrapSummary <- function(x, ..., sigdig = NULL) {
  if (is.null(sigdig)) {
    if (any(names(x) == "sigdig")) {
      sigdig <- x$sigdig
    } else {
      sigdig <- 3
    }
  }

  message <- x$message
  warnings <- x$warnings

  omega <- x$omega
  parFixedDf <- x$parFixedDf

  nboot <- x$nboot # nolint: object_usage_linter.
  cli::cli_h1(
    cli::col_red(
      "Summary of the bootstrap models (nboot: {nboot})"
    )
  )
  cli::cli_li(cli::col_magenta(
    cli::style_bold(
      "Omega matrices: mean, median, standard deviation, and confidence bousnds"
    ),
    cli::col_yellow(" (summary$omega)")
  ))

  lapply(seq_along(omega), function(x) {
    cli::cli_text(cli::col_green(paste0("$", names(omega)[x])))
    print(signif(omega[[x]], sigdig))
  })

  cli::cli_li(cli::col_magenta(
    cli::style_bold(
      "Estimated parameters: mean, median, standard deviation, and confidence bounds"
    ),
    cli::col_yellow(" (summary$parFixedDf)")
  ))
  lapply(seq_along(parFixedDf), function(x) {
    cli::cli_text(cli::col_yellow(paste0("$", names(parFixedDf)[x])))
    print(signif(parFixedDf[[x]], sigdig))
  })

  cli::cli_li(cli::cli_text(
    cli::bg_yellow(cli::style_bold("Messages")),
    cli::col_yellow(" (summary$message)")
  ))
  print(message)

  cli::cli_li(cli::cli_text(
    cli::bg_red(cli::style_bold(cli::col_white("Warnings"))),
    cli::col_yellow(" (summary$warnings)")
  ))
  print(warnings)

  cli::cli_h1("end")
  invisible(x)
}

#' Assign a set of variables to the nlmixr2 fit environment
#'
#' @param namedVars a named list of variables that need to be assigned to the given environment
#' @param fitobject the nlmixr2 fit object that contains its environment information
#' @noRd
#'
assignToEnv <- function(namedVars, fitobject) {
  if (!inherits(fitobject, "nlmixr2FitCore")) {
    stop("'fit' needs to be a nlmixr2 fit", call. = FALSE)
  }

  if (is.null(names(namedVars))) {
    stop("'namedVars needs to be a named list", call. = FALSE)
  }

  if (length(namedVars) != length(names(namedVars))) {
    stop("'namedVars does not have all the elements named", call. = FALSE)
  }
  env <- fitobject$env
  lapply(names(namedVars), function(x) {
    assign(x, namedVars[[x]], envir = env)
  })
}

# -- Delta-OFV diagnostic -----------------------------------------------------

# Objective function of the original data at the estimates in `ui`, with no
# estimation (EBEs only).  The control must be a plain list: est = "posthoc"
# defaults to interaction = FALSE (FOCE) and drops the `interaction` of a
# foceiControl() object, so it is passed explicitly.
.bootstrapPosthocObjf <- function(ui, data, interaction = 1L) {
  .fit <- suppressMessages(suppressWarnings(nlmixr2est::nlmixr2(
    ui,
    data = data,
    est = "posthoc",
    control = list(
      interaction = interaction,
      calcTables = FALSE,
      print = 0L,
      compress = FALSE
    )
  )))
  as.numeric(.fit$objf)
}

# Interaction setting matching the fit's objective function: the fit's own for
# FOCE-type fits, FOCEi (1) for methods without one (e.g. SAEM).
.bootstrapInteraction <- function(fit) {
  interaction <- fit$control$interaction
  if (is.null(interaction) || length(interaction) != 1L || is.na(interaction)) {
    return(1L)
  }
  as.integer(interaction)
}

# Successful replicate keys (1..nboot) recorded in a run directory's fit cache.
.bootstrapCachedFitKeys <- function(outputDir, nboot) {
  fit_cache <- nlmixr2utils::taskCache(outputDir, "fits")
  keys <- intersect(as.character(seq_len(nboot)), fit_cache$keys())
  keys[vapply(
    keys,
    function(key) isTRUE(fit_cache$get(key)$success),
    logical(1)
  )]
}

# Compute (or load from the run directory's posthoc cache) the Delta-OFV of
# each successful replicate's estimates on the original data, and assemble the
# data drawn by bootstrapPlot().
.bootstrapDeltaOfvData <- function(
  fit,
  fitKeys,
  outputDir,
  nboot,
  workers = NULL,
  rxThreads = NULL
) {
  if (length(fitKeys) == 0L) {
    cli::cli_abort(
      "No successful bootstrap replicates to compute the \u0394 objective function from."
    )
  }
  origData <- nlme::getData(fit)
  interaction <- .bootstrapInteraction(fit)
  fit_cache <- nlmixr2utils::taskCache(outputDir, "fits")
  posthoc_cache <- nlmixr2utils::taskCache(outputDir, "posthoc")

  # Reference: the original estimates evaluated in the same way, so that the
  # differences do not depend on how the original fit's OFV was computed
  # (e.g. a SAEM fit).
  if (!posthoc_cache$has("reference")) {
    posthoc_cache$put(
      "reference",
      .bootstrapPosthocObjf(fit$finalUiEnv, origData, interaction)
    )
  }

  pending <- setdiff(fitKeys, posthoc_cache$keys())
  if (length(pending) > 0L) {
    cli::cli_inform(c(
      "i" = "Evaluating the original data at {length(pending)} replicate estimate{?s} (\u0394 objective function)"
    ))
    effective_rx_threads <- nlmixr2utils::resolveRxThreads(workers, rxThreads)
    nlmixr2utils::.withWorkerPlan(workers, rxThreads = effective_rx_threads, {
      nlmixr2utils::.plap(
        pending,
        function(key) {
          rep_fit <- fit_cache$get(key)$value
          objf <- tryCatch(
            .bootstrapPosthocObjf(rep_fit$finalUiEnv, origData, interaction),
            error = function(e) NA_real_
          )
          posthoc_cache$put(key, objf)
          invisible(NULL)
        },
        rxThreads = effective_rx_threads,
        .label = function(key) paste0("\u0394 objective function ", key)
      )
    })
  }

  ref <- posthoc_cache$get("reference")
  delta <- vapply(fitKeys, function(key) posthoc_cache$get(key), numeric(1)) - ref
  nFailed <- sum(is.na(delta))
  delta <- delta[!is.na(delta)]
  if (nFailed > 0L) {
    cli::cli_warn(
      "The original data could not be evaluated at {nFailed} replicate estimate{?s}; {?it is/they are} omitted from the \u0394 objective function plot."
    )
  }
  nNegative <- sum(delta < -0.1)
  if (nNegative > 0L) {
    cli::cli_warn(c(
      "!" = "{nNegative} replicate estimate{?s} fit{?s/} the original data better than the original estimates (\u0394 objective function < -0.1).",
      "i" = "The original fit may not have reached the minimum; the plot uses absolute values."
    ))
  }
  .bootstrapPlotData(delta, nPar = sum(!fit$iniDf$fix), nboot = nboot, outputDir = outputDir)
}

# Assemble the curves drawn by bootstrapPlot() from the Delta-OFV values.
.bootstrapPlotData <- function(delta, nPar, nboot, outputDir) {
  .deltaO <- sort(abs(delta))
  .deltaN <- length(.deltaO)
  .refQ <- seq(0, 0.99, 0.01)
  .levels <- c("Reference distribution", "\u0394 objective function")
  .chisq <- rbind(
    data.frame(
      deltaofv = stats::qchisq(.refQ, df = nPar),
      quantiles = .refQ,
      Distribution = 1L
    ),
    data.frame(
      deltaofv = .deltaO,
      quantiles = seq_len(.deltaN) / .deltaN,
      Distribution = 2L
    )
  )
  .chisq$Distribution <- factor(.chisq$Distribution, c(1L, 2L), .levels)
  .df2 <- round(mean(.deltaO))
  .delta70 <- if (.deltaN > 1L) {
    stats::approx(seq_len(.deltaN) / .deltaN, .deltaO, xout = 0.7, rule = 2)$y
  } else {
    .deltaO
  }
  .dfD <- data.frame(
    label = paste(c("df\u2248", "df="), c(.df2, nPar)),
    Distribution = factor(c(2L, 1L), c(1L, 2L), .levels),
    quantiles = 0.7,
    deltaofv = c(.delta70, stats::qchisq(0.7, df = nPar))
  )
  list(
    chisq = .chisq,
    dfD = .dfD,
    deltaN = .deltaN,
    df2 = .df2,
    nPar = nPar,
    nboot = nboot,
    outputDir = normalizePath(outputDir, mustWork = FALSE)
  )
}

.bootstrapPlotGg <- function(plotData) {
  .caption <- "\u0394 objective function curve should be on or below the reference distribution curve"
  .plot <- ggplot2::ggplot(
    plotData$chisq,
    ggplot2::aes(.data$quantiles, .data$deltaofv, color = .data$Distribution)
  ) +
    ggplot2::geom_line() +
    ggplot2::geom_text(
      data = plotData$dfD,
      ggplot2::aes(label = .data$label),
      hjust = 0
    ) +
    ggplot2::ylab("\u0394 objective function") +
    ggplot2::xlab("Distribution quantiles") +
    ggplot2::scale_color_manual(values = c("red", "blue")) +
    rxode2::rxTheme() +
    ggplot2::theme(legend.position = "bottom", legend.box = "horizontal")

  if (requireNamespace("ggtext", quietly = TRUE)) {
    .plot +
      ggplot2::theme(
        plot.title = ggtext::element_markdown(),
        legend.position = "none"
      ) +
      ggplot2::labs(
        title = paste0(
          'Bootstrap <span style="color:blue;">\u0394 objective function (',
          plotData$deltaN,
          " models, df\u2248",
          plotData$df2,
          ')</span> vs <span style="color:red;">reference \u03C7\u00B2(df=',
          plotData$nPar,
          ")</span>"
        ),
        caption = .caption
      )
  } else {
    .plot +
      ggplot2::labs(
        title = paste0(
          "Bootstrap \u0394 objective function (",
          plotData$deltaN,
          " models, df\u2248",
          plotData$df2,
          ") vs reference \u03C7\u00B2(df=",
          plotData$nPar,
          ")"
        ),
        caption = .caption
      )
  }
}

#' @title Produce delta objective function for bootstrap
#'
#' @description
#' Plots the distribution of the \eqn{\Delta}OFV obtained by evaluating the
#' objective function of the original data at each bootstrap replicate's
#' estimates, against a \eqn{\chi^2} distribution with degrees of freedom equal
#' to the number of estimated parameters (Niebecker & Karlsson 2013). The
#' \eqn{\Delta}OFV curve should lie on or below the reference curve.
#'
#' The data are computed by `runBootstrap(plotHist = TRUE)`. For a fit that has
#' been through `runBootstrap()` without it, they are computed here from the
#' fits cached in the bootstrap run directory, and stored in
#' `fit$bootstrap$plotData`; no replicate is refitted.
#'
#' @param x A fit that has been through [runBootstrap()], or the list returned
#'   by `runBootstrap(plotHist = TRUE)`.
#' @param workers,rxThreads Passed on when the \eqn{\Delta}OFV values have to
#'   be computed; see [runBootstrap()].
#' @param ... Not used.
#' @return A ggplot object.
#' @author Vipul Mann,  Matthew L. Fidler
#' @references
#' R Niebecker,  MO Karlsson. (2013)
#' *Are datasets for NLME models large enough for a bootstrap to provide reliable parameter uncertainty distributions?*
#' PAGE 2013.
#' <https://www.page-meeting.org/?abstract=2899>
#' @export
bootstrapPlot <- function(x, ...) {
  UseMethod("bootstrapPlot")
}

#' @rdname bootstrapPlot
#' @export
#' @importFrom ggplot2 .data
bootstrapPlot.nlmixr2FitCore <- function(x, ..., workers = NULL, rxThreads = NULL) {
  boot <- x$bootstrap
  if (is.null(boot)) {
    cli::cli_abort(c(
      "This fit has no bootstrap results.",
      "i" = "Run {.code runBootstrap(fit)} first."
    ))
  }
  plotData <- boot$plotData
  current <- !is.null(plotData) &&
    identical(plotData$nboot, boot$nboot) &&
    identical(plotData$outputDir, normalizePath(boot$outputDir, mustWork = FALSE))
  if (!current) {
    if (!dir.exists(boot$outputDir)) {
      cli::cli_abort(c(
        "The bootstrap run directory {.path {boot$outputDir}} no longer exists.",
        "i" = "Rerun {.code runBootstrap(fit, plotHist = TRUE)}."
      ))
    }
    plotData <- .bootstrapDeltaOfvData(
      x,
      fitKeys = .bootstrapCachedFitKeys(boot$outputDir, boot$nboot),
      outputDir = boot$outputDir,
      nboot = boot$nboot,
      workers = workers,
      rxThreads = rxThreads
    )
    boot$plotData <- plotData
    assign("bootstrap", boot, envir = x$env)
  }
  .bootstrapPlotGg(plotData)
}

#' @rdname bootstrapPlot
#' @export
bootstrapPlot.default <- function(x, ...) {
  if (is.list(x) && !is.null(x$plotData)) {
    return(.bootstrapPlotGg(x$plotData))
  }
  cli::cli_abort(c(
    "{.fn bootstrapPlot} needs a fit that has been through {.fn runBootstrap}, or the result of {.code runBootstrap(plotHist = TRUE)}."
  ))
}
