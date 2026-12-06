# nlmixr2boot (development version)

* `bootstrapPlot()` now works after `runBootstrap()`. It previously looked
  for the `bootSummary` object left by `nlmixr2extra::bootstrapFit()`, which
  `runBootstrap()` does not create, and always stopped with "this nlmixr2
  object does not include boostrap distribution statics". The ΔOFV data are
  computed from the fits cached in the run directory (no replicate is
  refitted) and stored in `fit$bootstrap$plotData`.
* `runBootstrap(plotHist = TRUE)` now computes the ΔOFV diagnostic data; the
  argument was previously accepted but ignored. The data are returned as
  `plotData` and stored in `fit$bootstrap$plotData`, and the per-replicate
  objective function evaluations are cached in `posthoc_cache/` so they are
  not repeated when a run is resumed or extended. `bootstrapPlot()` also
  accepts the list returned by `runBootstrap(plotHist = TRUE)`.
* The ΔOFV values are now computed on the same objective function as the
  original fit. `est = "posthoc"` defaults to FOCE (`interaction = FALSE`),
  so for models with proportional or combined residual error the values were
  shifted relative to a FOCEi fit; the fit's own `interaction` setting
  (FOCEi for methods without one, such as SAEM) is now passed explicitly,
  and the reference is evaluated the same way. A warning is given when
  replicate estimates fit the original data better than the original
  estimates.
* The reference χ² distribution uses the number of estimated parameters
  (fixed parameters are no longer counted).
* Without the ggtext package, `bootstrapPlot()` returned only the plot
  labels instead of the plot; the title markup is also corrected.
* `fit$bootstrap` gains a `fitName` element.

# nlmixr2boot 0.4

* `runBootstrap()` (and `modelBootstrap()`) gained an `rxThreads` argument
  giving explicit, independent control over the number of rxode2 OpenMP
  threads used per parallel `workers` process. Whenever more than one
  worker is involved, `workers * rxThreads` is checked against the
  machine's physical core count before any fitting starts, and the call
  aborts with an explanatory error if it would be exceeded -- each
  parallel worker runs its own independent rxode2 thread pool, so an
  unconstrained combination could otherwise request far more OS threads
  than the machine has. A single worker is never subject to this check.
  Requires `nlmixr2utils (>= 0.3)`.
* **Breaking change:** an existing `runBootstrap(workers = N, ...)` call
  with `N > 1` (or `workers = "auto"`) that does not also set `rxThreads`
  may now abort on most multi-core machines, where it previously ran
  silently oversubscribed. Set `rxThreads` explicitly (e.g. `rxThreads =
  1`) to restore the prior behavior.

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
