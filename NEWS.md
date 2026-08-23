# nlmixr2boot 0.3

* Fixed `sampling(performStrat = TRUE)` (and therefore `runBootstrap(stratVar = ...)`) always returning the same recycled, non-random subset instead of actually resampling subjects within each stratum.
* Fixed `bootstrapFoldGen()` only assigning real folds to the first stratum/class, leaving most rows with an invalid `fold = 0` whenever `nfold < length(y)`.
* Fixed the internal ID-column lookup used by `bootstrapNormalizedData()` and the default (unstratified) path of `bootstrapFoldGen()`, which could silently pick the wrong column whenever `ID` was not the first column in the dataset.
* Fixed `fit$bootstrap$covMatrix`/`corMatrix`, which were always `NULL` due to a naming mismatch, and are now populated as documented.
* `runBootstrap(..., stdErrType = "se")` now computes a distinct normal-approximation standard error using `nSampIndiv`, instead of duplicating `stdErrType = "sd"`.
* When enough replicates are available for a well-conditioned estimate, `runBootstrap()` now registers the bootstrap covariance on the fit so `nlmixr2est::setCov(fit, "boot<nboot>")` can switch the fit's active covariance to it.
* Various smaller correctness, documentation, and internal consistency fixes.

# nlmixr2boot 0.2

* `runBootstrap()` now writes canonical shared `raw_results.*` artifacts, uses the common numbered run-directory and task-cache helpers from `nlmixr2utils`, and records a stable bootstrap master seed for restartable runs.

# nlmixr2boot 0.1

* Initial package split from `nlmixr2extra`, providing `runBootstrap()`,
  `sampling()`, `bootstrapNormalizedData()`, bootstrap summaries, tests, and the
  bootstrap vignette as a standalone package depending on `nlmixr2utils`.
