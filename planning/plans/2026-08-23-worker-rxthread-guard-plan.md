# Worker/rxode2-Thread Oversubscription Guard Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Prevent `workers` (parallel refit processes) and rxode2's per-process
thread count from silently multiplying past the machine's core count, and
give users an explicit `rxThreads` control alongside the existing `workers`
control, in both `nlmixr2boot::runBootstrap()` and `nlmixr2scm::runSCM()`.

**Architecture:** All resolution/validation/guard logic lives once in
`nlmixr2utils` (`resolveRxThreads()`, `.withWorkerPlan()`, `.plap()`).
`nlmixr2boot` and `nlmixr2scm` each add a `rxThreads = NULL` argument to
their `workers`-taking entry points and thread the already-resolved value
through to their own `.withWorkerPlan()`/`.plap()` call sites — no guard
logic is duplicated in either consumer package.

**Tech Stack:** R, `future`/`future.apply` (parallel workers), `rxode2`
(OpenMP thread control via `setRxThreads()`/`getRxThreads()`), `cli`
(console output), `testthat` edition 3.

**Spec:** `planning/specs/2026-08-23-worker-rxthread-guard-design.md`

---

## Repo map

| Repo | Path | Role |
|---|---|---|
| `nlmixr2utils` | `C:\Users\justin\Documents\GitHub\nlmixr2utils` | Implements the guard, `resolveRxThreads()`, and `rxThreads` propagation |
| `nlmixr2boot` | `C:\Users\justin\Documents\GitHub\nlmixr2boot` | Consumer: `runBootstrap()` / `modelBootstrap()` |
| `nlmixr2scm` | `C:\Users\justin\Documents\GitHub\nlmixr2scm` | Consumer: `runSCM()` / `forwardSearch()` / `backwardSearch()` / `.fitCandidatePairs()` |

**Order matters:** Tasks 1–6 (`nlmixr2utils`) must land and be loadable
before Tasks 7–12 (`nlmixr2boot`) or 13–18 (`nlmixr2scm`) can be tested,
because those consumer packages call the new `nlmixr2utils` exports
directly. Within `nlmixr2boot` and `nlmixr2scm`, tasks are independent of
each other and can be done in either order once `nlmixr2utils` is ready.

**Critical environment check before starting:** all three packages must be
loaded from these local checkouts, not from an installed library copy.
Run this before Task 1 and confirm the printed path matches:

```r
# From an R session, for each package:
find.package("nlmixr2utils")
```

If the returned path is not under `C:\Users\justin\Documents\GitHub\`,
`devtools::load_all()` inside each repo (rather than `library()`) must be
used throughout — every "Run:" command in this plan that loads a package
does so via `devtools::load_all(quiet = TRUE)` for exactly this reason. Do
not substitute `library(nlmixr2utils)` anywhere in this plan.

---

# Part A — `nlmixr2utils`

### Task 1: `.validateRxThreads()`

**Files:**
- Modify: `R/utils.R` (add after the existing `.validateWorkers()` function, which ends at line 71)
- Test: `tests/testthat/test-utils.R`

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-utils.R`, in a new section after the existing
`.plap` section header (before the `.withWorkerPlan` section header, i.e.
insert before line 121 `# .withWorkerPlan` in the current file):

```r
# =============================================================================
# .validateRxThreads
# =============================================================================

test_that(".validateRxThreads: accepts NULL", {
  expect_no_error(.cur$.validateRxThreads(NULL))
})

test_that(".validateRxThreads: accepts 'auto'", {
  expect_no_error(.cur$.validateRxThreads("auto"))
})

test_that(".validateRxThreads: accepts a positive integer", {
  expect_no_error(.cur$.validateRxThreads(4L))
})

test_that(".validateRxThreads: rejects invalid values", {
  bad_values <- list(0, -1, NA_real_, NaN, Inf, c(1, 2), 1.5, "bad")

  for (rxThreads in bad_values) {
    expect_error(.cur$.validateRxThreads(rxThreads), "rxThreads")
  }
})
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
from `C:\Users\justin\Documents\GitHub\nlmixr2utils`
Expected: FAIL with `could not find function ".validateRxThreads"` (or
similar `$` on NULL error from `.cur$.validateRxThreads`).

- [ ] **Step 3: Write the implementation**

Add to `R/utils.R`, immediately after the closing `}` of `.validateWorkers()`
(current line 71):

```r

#' Validate an rxode2-threads-per-worker specification
#'
#' @param rxThreads \code{NULL}, \code{"auto"}, \code{1}, or a positive
#'   integer.
#' @return Invisibly returns \code{NULL} when \code{rxThreads} is valid.
#' @examples
#' .validateRxThreads(1L)
#' .validateRxThreads("auto")
#' @export
.validateRxThreads <- function(rxThreads) {
  if (is.null(rxThreads) || identical(rxThreads, "auto")) {
    return(invisible(NULL))
  }
  if (
    !is.numeric(rxThreads) ||
      length(rxThreads) != 1L ||
      is.na(rxThreads) ||
      !is.finite(rxThreads) ||
      rxThreads < 1 ||
      rxThreads != as.integer(rxThreads)
  ) {
    cli::cli_abort(
      "{.arg rxThreads} must be NULL, \"auto\", 1, or a positive integer."
    )
  }
  invisible(NULL)
}
```

- [ ] **Step 4: Regenerate NAMESPACE**

Run: `Rscript -e "devtools::document(quiet = TRUE)"` from
`C:\Users\justin\Documents\GitHub\nlmixr2utils`

Check `git diff NAMESPACE` afterward: it should add exactly one line,
`export(.validateRxThreads)`. If a locally-installed newer `roxygen2`
reformats unrelated lines (e.g. the `importFrom(...)` block) or bumps
`RoxygenNote`/`Config/roxygen2/version` in `DESCRIPTION`, revert those
specific unrelated lines by hand (do not `git checkout --` the whole file,
since that would also discard the `export(.validateRxThreads)` line) —
this has happened before in this codebase's history; only the new export
line should remain in the diff.

- [ ] **Step 5: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS, all `.validateRxThreads` tests green.

- [ ] **Step 6: Commit**

```bash
git add R/utils.R NAMESPACE tests/testthat/test-utils.R
git commit -m "Add .validateRxThreads() for the rxThreads control"
```

---

### Task 2: `.resolveEffectiveWorkers()` and `.resolveTotalCores()`

**Files:**
- Modify: `R/utils.R` (add after `.validateRxThreads()` from Task 1)
- Test: `tests/testthat/test-utils.R`

These are internal (unexported, `@noRd`) helpers — accessed in tests via
the existing `.cur <- loadNamespace("nlmixr2utils")` pattern, which exposes
every object in the namespace regardless of export status.

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-utils.R`, right after the `.validateRxThreads`
section added in Task 1:

```r
# =============================================================================
# .resolveEffectiveWorkers / .resolveTotalCores
# =============================================================================

test_that(".resolveEffectiveWorkers: explicit integer passes through", {
  expect_equal(.cur$.resolveEffectiveWorkers(4L), 4L)
})

test_that(".resolveEffectiveWorkers: NULL reflects the ambient plan", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)

  future::plan("sequential")
  expect_equal(.cur$.resolveEffectiveWorkers(NULL), 1L)

  future::plan("multisession", workers = 2L)
  expect_equal(.cur$.resolveEffectiveWorkers(NULL), 2L)
})

test_that(".resolveEffectiveWorkers: 'auto' returns a positive integer", {
  skip_if_not_installed("future")
  result <- .cur$.resolveEffectiveWorkers("auto")
  expect_type(result, "integer")
  expect_gte(result, 1L)
})

test_that(".resolveTotalCores: returns a positive integer or NA_integer_", {
  result <- .cur$.resolveTotalCores()
  expect_true(is.na(result) || (is.numeric(result) && result >= 1L))
})
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: FAIL — `.resolveEffectiveWorkers`/`.resolveTotalCores` not found.

- [ ] **Step 3: Write the implementation**

Add to `R/utils.R`, after `.validateRxThreads()`:

```r

#' Resolve the effective number of parallel workers for a workers=
#' specification, without changing the current future plan
#'
#' @param workers \code{NULL}, \code{"auto"}, or a positive integer -- same
#'   values accepted by \code{.withWorkerPlan()}'s \code{workers} argument.
#' @return integer; the number of workers that would actually be used. For
#'   \code{NULL}, this reflects the number of workers in the *currently
#'   active* \code{future} plan (\code{1L} for a \code{sequential} plan),
#'   not a hypothetical future one.
#' @noRd
.resolveEffectiveWorkers <- function(workers) {
  if (is.null(workers)) {
    if (requireNamespace("future", quietly = TRUE)) {
      return(as.integer(future::nbrOfWorkers()))
    }
    return(1L)
  }
  if (identical(workers, "auto")) {
    if (requireNamespace("future", quietly = TRUE)) {
      return(max(1L, as.integer(future::availableCores(omit = 1L))))
    }
    return(1L)
  }
  as.integer(workers)
}

#' Resolve the total logical core count for the oversubscription guard
#'
#' @return integer core count, or \code{NA_integer_} if it cannot be
#'   determined (the guard is skipped in that case rather than blocking on
#'   an unknown core count).
#' @noRd
.resolveTotalCores <- function() {
  if (requireNamespace("future", quietly = TRUE)) {
    n <- suppressWarnings(as.integer(future::availableCores()))
    if (!is.na(n) && n >= 1L) {
      return(n)
    }
  }
  n <- suppressWarnings(as.integer(parallel::detectCores()))
  if (!is.na(n) && n >= 1L) {
    return(n)
  }
  NA_integer_
}
```

- [ ] **Step 4: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS.

- [ ] **Step 5: Commit**

```bash
git add R/utils.R tests/testthat/test-utils.R
git commit -m "Add internal .resolveEffectiveWorkers()/.resolveTotalCores() helpers"
```

---

### Task 3: `resolveRxThreads()` (exported)

**Files:**
- Modify: `R/utils.R` (add after `.resolveTotalCores()` from Task 2)
- Test: `tests/testthat/test-utils.R`

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-utils.R`:

```r
# =============================================================================
# resolveRxThreads
# =============================================================================

test_that("resolveRxThreads: NULL returns the current rxode2 thread count", {
  skip_if_not_installed("rxode2")
  expect_equal(
    .cur$resolveRxThreads(workers = NULL, rxThreads = NULL),
    as.integer(rxode2::getRxThreads())
  )
})

test_that("resolveRxThreads: explicit integer passes through", {
  expect_equal(.cur$resolveRxThreads(workers = 4L, rxThreads = 2L), 2L)
})

test_that("resolveRxThreads: 'auto' divides total cores by effective workers", {
  skip_if_not_installed("future")
  totalCores <- .cur$.resolveTotalCores()
  skip_if(is.na(totalCores), "total core count could not be determined")

  result <- .cur$resolveRxThreads(workers = 2L, rxThreads = "auto")
  expect_equal(result, max(1L, as.integer(floor(totalCores / 2L))))
})

test_that("resolveRxThreads: 'auto' never returns less than 1", {
  skip_if_not_installed("future")
  totalCores <- .cur$.resolveTotalCores()
  skip_if(is.na(totalCores), "total core count could not be determined")

  # deliberately request far more workers than cores, to force the floor
  result <- .cur$resolveRxThreads(
    workers = totalCores * 100L,
    rxThreads = "auto"
  )
  expect_equal(result, 1L)
})

test_that("resolveRxThreads: rejects invalid rxThreads", {
  expect_error(
    .cur$resolveRxThreads(workers = NULL, rxThreads = -1),
    "rxThreads"
  )
})
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: FAIL — `resolveRxThreads` not found.

- [ ] **Step 3: Write the implementation**

Add to `R/utils.R`, after `.resolveTotalCores()`:

```r

#' Resolve the effective rxode2 threads-per-worker for an rxThreads=
#' specification
#'
#' @param workers the same \code{workers} value passed to the caller's own
#'   \code{workers=} argument -- used only to compute \code{rxThreads =
#'   "auto"}.
#' @param rxThreads \code{NULL} (use the current \code{rxode2::getRxThreads()}
#'   value), \code{"auto"} (divide the total core count evenly across
#'   \code{workers}, minimum \code{1}), or a positive integer.
#' @return integer; the rxode2 thread count that would actually be used.
#' @examples
#' resolveRxThreads(NULL, NULL)
#' resolveRxThreads(4L, "auto")
#' @export
resolveRxThreads <- function(workers, rxThreads = NULL) {
  .validateRxThreads(rxThreads)
  if (is.null(rxThreads)) {
    return(as.integer(rxode2::getRxThreads()))
  }
  if (identical(rxThreads, "auto")) {
    effectiveWorkers <- .resolveEffectiveWorkers(workers)
    totalCores <- .resolveTotalCores()
    if (is.na(totalCores)) {
      return(as.integer(rxode2::getRxThreads()))
    }
    return(max(1L, as.integer(floor(totalCores / effectiveWorkers))))
  }
  as.integer(rxThreads)
}
```

- [ ] **Step 4: Regenerate NAMESPACE**

Run: `Rscript -e "devtools::document(quiet = TRUE)"`

Check `git diff NAMESPACE`: should add exactly one new line,
`export(resolveRxThreads)`, alongside the `export(.validateRxThreads)` line
from Task 1. Revert any unrelated formatting churn as in Task 1 Step 4.

- [ ] **Step 5: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add R/utils.R NAMESPACE tests/testthat/test-utils.R
git commit -m "Add resolveRxThreads()"
```

---

### Task 4: Add the oversubscription guard and `rxThreads` to `.withWorkerPlan()`

**Files:**
- Modify: `R/utils.R:85-110` (the current `.withWorkerPlan()` function)
- Modify: `tests/testthat/test-utils.R:129-133` (one existing test needs its
  rationale comment updated — behavior is unchanged for this specific case,
  see Step 3)
- Test: `tests/testthat/test-utils.R` (new tests)

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-utils.R`, in the existing `.withWorkerPlan`
section (after the last existing test in that section, currently ending at
line 196 `})`):

```r

test_that(".withWorkerPlan: guard fires when workers * rxThreads exceeds cores", {
  skip_if_not_installed("future")
  totalCores <- .cur$.resolveTotalCores()
  skip_if(is.na(totalCores), "total core count could not be determined")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)

  expect_error(
    .cur$.withWorkerPlan(
      workers = totalCores,
      rxThreads = totalCores,
      expr = NULL
    ),
    class = "rlang_error"
  )
})

test_that(".withWorkerPlan: guard does not fire when product is within cores", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)

  expect_equal(
    .cur$.withWorkerPlan(workers = 1L, rxThreads = 1L, expr = 41 + 1),
    42
  )
})

test_that(".withWorkerPlan: guard fires for an ambient parallel plan when workers = NULL", {
  skip_if_not_installed("future")
  totalCores <- .cur$.resolveTotalCores()
  skip_if(is.na(totalCores), "total core count could not be determined")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)

  future::plan("multisession", workers = totalCores)

  expect_error(
    .cur$.withWorkerPlan(
      workers = NULL,
      rxThreads = totalCores,
      expr = NULL
    ),
    class = "rlang_error"
  )
})

test_that(".withWorkerPlan: prints effective workers/threads/cores info", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)

  expect_message(
    .cur$.withWorkerPlan(workers = 1L, rxThreads = 1L, expr = NULL),
    "Workers"
  )
})

test_that(".withWorkerPlan: restores rxode2 thread count on clean exit", {
  skip_if_not_installed("future")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(threads_before), add = TRUE)

  .cur$.withWorkerPlan(workers = 1L, rxThreads = 1L, expr = NULL)

  expect_equal(rxode2::getRxThreads(), threads_before)
})

test_that(".withWorkerPlan: restores rxode2 thread count when expr throws", {
  skip_if_not_installed("future")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(threads_before), add = TRUE)

  try(
    .cur$.withWorkerPlan(
      workers = 1L,
      rxThreads = 1L,
      expr = stop("intentional error")
    ),
    silent = TRUE
  )

  expect_equal(rxode2::getRxThreads(), threads_before)
})

test_that(".withWorkerPlan: rxThreads propagates to the main-session rxode2 setting", {
  skip_if_not_installed("future")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(threads_before), add = TRUE)

  target <- if (threads_before == 1L) 2L else 1L
  result <- .cur$.withWorkerPlan(
    workers = 1L,
    rxThreads = target,
    expr = rxode2::getRxThreads()
  )

  expect_equal(result, target)
})
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: FAIL — `unused argument (rxThreads = ...)` errors, since
`.withWorkerPlan()` doesn't accept `rxThreads` yet.

- [ ] **Step 3: Update the one existing test whose rationale comment goes stale**

The existing test at (current) lines 129–133:

```r
test_that(".withWorkerPlan: NULL workers works without future installed", {
  # NULL path short-circuits before any requireNamespace("future") check
  result <- .cur$.withWorkerPlan(NULL, "hello")
  expect_equal(result, "hello")
})
```

The comment is no longer accurate — after this task, the `NULL` path no
longer short-circuits before any `future` check, because it now needs
`future::nbrOfWorkers()` to detect an ambient parallel plan. The assertion
itself (`workers = NULL` still evaluates and returns `expr`'s value) stays
true and does not need a `skip_if_not_installed("future")` guard added,
because `.resolveEffectiveWorkers(NULL)` degrades to `1L` when `future`
isn't installed rather than erroring — so the behavior under test still
holds either way. Replace just the comment:

```r
test_that(".withWorkerPlan: NULL workers works without future installed", {
  # NULL still evaluates expr and returns its value; the guard's own
  # effective-workers resolution degrades to 1L (not an error) when
  # future isn't installed, so this path stays available either way.
  result <- .cur$.withWorkerPlan(NULL, "hello")
  expect_equal(result, "hello")
})
```

- [ ] **Step 4: Write the implementation**

Replace `.withWorkerPlan()` in `R/utils.R` (current lines 73–110, the full
roxygen block plus function body) with:

```r
#' Temporarily set a future parallel plan for the duration of an expression
#'
#' Also guards against requesting more OS threads than the machine has: the
#' *effective* number of workers (from \code{workers}, or from the ambient
#' \code{future} plan when \code{workers = NULL}) times the *effective*
#' number of rxode2 threads per worker (from \code{rxThreads}, or from
#' \code{rxode2::getRxThreads()} when \code{rxThreads = NULL}) must not
#' exceed the total core count, or the call aborts before anything is
#' evaluated or any global state is changed.
#'
#' @param workers \code{NULL} (leave the current plan unchanged),
#'   \code{1} (force sequential), a positive integer (use that many
#'   \code{multisession} workers), or \code{"auto"} (use
#'   \code{future::availableCores(omit = 1)}).
#' @param expr expression to evaluate; the prior plan and the prior rxode2
#'   thread count are always restored on exit, even if \code{expr} throws an
#'   error.
#' @param rxThreads \code{NULL} (use the current \code{rxode2::getRxThreads()}
#'   value), \code{"auto"} (divide the total core count evenly across the
#'   effective worker count), or a positive integer -- the rxode2 thread
#'   count applied in the main session for the duration of \code{expr}, and
#'   propagated into any parallel workers via \code{.plap(rxThreads = ...)}
#'   (this function does not itself reach into worker processes).
#' @return value of \code{expr}
#' @examples
#' .withWorkerPlan(NULL, 1 + 1)
#' @export
.withWorkerPlan <- function(workers, expr, rxThreads = NULL) {
  .validateWorkers(workers)

  effectiveRxThreads <- resolveRxThreads(workers, rxThreads)
  effectiveWorkers <- .resolveEffectiveWorkers(workers)
  totalCores <- .resolveTotalCores()
  requested <- effectiveWorkers * effectiveRxThreads

  cli::cli_inform(c(
    "i" = "Workers                 : {effectiveWorkers}",
    "i" = "rxode2 threads / worker : {effectiveRxThreads}",
    "i" = "Total threads requested : {requested}",
    "i" = "Cores available         : {if (is.na(totalCores)) 'unknown' else totalCores}"
  ))

  if (!is.na(totalCores) && requested > totalCores) {
    cli::cli_abort(c(
      "!" = paste0(
        "Requested {effectiveWorkers} worker{?s} x {effectiveRxThreads} ",
        "rxode2 thread{?s} = {requested} threads, but only {totalCores} ",
        "core{?s} {?is/are} available."
      ),
      "i" = paste0(
        "Lower {.arg workers}, or set {.arg rxThreads} (e.g. ",
        "{.code rxThreads = 1}) so their product is <= {totalCores}."
      )
    ))
  }

  origThreads <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(origThreads), add = TRUE)

  if (is.null(workers)) {
    rxode2::setRxThreads(effectiveRxThreads)
    return(force(expr))
  }
  if (!requireNamespace("future", quietly = TRUE)) {
    cli::cli_warn(c(
      "!" = "Package {.pkg future} is not installed.",
      "i" = "Ignoring {.arg workers} and running sequentially."
    ))
    rxode2::setRxThreads(effectiveRxThreads)
    return(force(expr))
  }
  if (identical(workers, "auto")) {
    workers <- max(1L, as.integer(future::availableCores(omit = 1L)))
  } else {
    workers <- as.integer(workers)
  }
  oplan <- future::plan()
  on.exit(future::plan(oplan), add = TRUE)
  if (workers == 1L) {
    future::plan("sequential")
  } else {
    future::plan("multisession", workers = workers)
  }
  rxode2::setRxThreads(effectiveRxThreads)
  force(expr)
}
```

- [ ] **Step 5: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS, all tests in the file green (including the pre-existing
ones from before this task — this is the point where a regression in the
existing `.withWorkerPlan` tests would show up).

- [ ] **Step 6: Commit**

```bash
git add R/utils.R tests/testthat/test-utils.R
git commit -m "Add oversubscription guard and rxThreads to .withWorkerPlan()"
```

---

### Task 5: Add `rxThreads` propagation to `.plap()`

**Files:**
- Modify: `R/utils.R:1-44` (the current `.plap()` function)
- Test: `tests/testthat/test-utils.R`

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-utils.R`, in the existing `.plap` section
(after the last existing test in that section, currently ending at line
119 `})`):

```r

test_that(".plap: rxThreads propagates under a sequential plan", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(threads_before), add = TRUE)
  future::plan("sequential")

  target <- if (threads_before == 1L) 2L else 1L
  res <- .cur$.plap(1:2, function(x) rxode2::getRxThreads(), rxThreads = target)

  expect_equal(unlist(res), c(target, target))
})

test_that(".plap: rxThreads propagates under a multisession plan", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  future::plan("multisession", workers = 2L)

  res <- .cur$.plap(1:2, function(x) rxode2::getRxThreads(), rxThreads = 1L)

  expect_equal(unlist(res), c(1L, 1L))
})

test_that(".plap: NULL rxThreads leaves FUN unwrapped (no rxode2 call forced)", {
  # FUN must run unchanged when rxThreads is NULL -- confirmed by a FUN that
  # has nothing to do with rxode2 at all still working normally.
  res <- .cur$.plap(1:3, function(x) x * 2, rxThreads = NULL)
  expect_equal(unlist(res), c(2, 4, 6))
})
```

- [ ] **Step 2: Run tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: FAIL — `unused argument (rxThreads = ...)`.

- [ ] **Step 3: Write the implementation**

Replace `.plap()` in `R/utils.R` (current lines 1–44, the full roxygen
block plus function body) with:

```r
#' Apply FUN over X with optional parallel execution and progress reporting
#'
#' When \pkg{future.apply} is available, uses \code{future_lapply()} under the
#' current \code{future::plan()}.  If \pkg{progressr} is also available,
#' progress is reported.  Otherwise falls back to \code{base::lapply()}.
#'
#' @param X       vector or list to iterate over
#' @param FUN     function applied to each element of \code{X}
#' @param ...     additional arguments passed to \code{FUN}
#' @param rxThreads optional; when not \code{NULL}, every call to \code{FUN}
#'   is preceded by \code{rxode2::setRxThreads(rxThreads)} -- applied
#'   identically whether the call runs in the main process or inside a
#'   parallel worker, since each \code{multisession} worker is a separate
#'   process that does not inherit the main session's rxode2 thread setting.
#' @param .label  optional \code{function(x) -> character} producing a per-item
#'   progress label; \code{x} is each element of \code{X}
#' @return list of results in the same order as \code{X}
#' @examples
#' .plap(1:3, function(x) x * 2)
#' @export
.plap <- function(X, FUN, ..., rxThreads = NULL, .label = NULL) {
  wrappedFUN <- if (!is.null(rxThreads)) {
    force(rxThreads)
    force(FUN)
    function(x, ...) {
      rxode2::setRxThreads(rxThreads)
      FUN(x, ...)
    }
  } else {
    FUN
  }

  if (!requireNamespace("future.apply", quietly = TRUE)) {
    return(lapply(X, wrappedFUN, ...))
  }

  if (!requireNamespace("progressr", quietly = TRUE)) {
    return(future.apply::future_lapply(
      X,
      wrappedFUN,
      ...,
      future.seed = TRUE,
      future.packages = "nlmixr2utils"
    ))
  }

  progressr::with_progress({
    p <- progressr::progressor(steps = length(X))
    future.apply::future_lapply(
      X,
      function(x, ...) {
        on.exit(p(message = if (!is.null(.label)) .label(x) else ""))
        wrappedFUN(x, ...)
      },
      ...,
      future.seed = TRUE,
      future.packages = "nlmixr2utils"
    )
  })
}
```

- [ ] **Step 4: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS.

- [ ] **Step 5: Run the full nlmixr2utils test suite**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); devtools::test()"`
from `C:\Users\justin\Documents\GitHub\nlmixr2utils`
Expected: 0 failures across the whole suite (`test-knit_printEquation.R`,
`test-raw-results.R`, `test-run-cache.R`, `test-utils.R`) — this is the
first point where a regression in unrelated `nlmixr2utils` functionality
(e.g. anything else that calls `.plap()`/`.withWorkerPlan()` internally)
would surface.

- [ ] **Step 6: Commit**

```bash
git add R/utils.R tests/testthat/test-utils.R
git commit -m "Add rxThreads propagation to .plap()"
```

---

### Task 6: Version bump and NEWS

**Files:**
- Modify: `DESCRIPTION:3` (`Version: 0.2` → `Version: 0.3`)
- Modify: `NEWS.md` (add new top entry)

- [ ] **Step 1: Check current NEWS.md format**

Run: `Rscript -e "cat(readLines('NEWS.md', n = 5), sep = '\n')"` from
`C:\Users\justin\Documents\GitHub\nlmixr2utils` to confirm the heading
style before adding a new entry in the same format
(`# nlmixr2utils <version>` followed by `* ` bullet points, matching the
pattern already used in `nlmixr2boot`'s and `nlmixr2scm`'s own `NEWS.md`
files).

- [ ] **Step 2: Bump the version**

In `DESCRIPTION`, change line 3 from `Version: 0.2` to `Version: 0.3`.

- [ ] **Step 3: Add the NEWS.md entry**

Add at the top of `NEWS.md`:

```markdown
# nlmixr2utils 0.3

* `.withWorkerPlan()` now guards against requesting more parallel OS threads
  than the machine has: it checks the effective worker count (from
  `workers`, or from the ambient `future` plan when `workers = NULL`) times
  the effective rxode2 thread count per worker (from the new `rxThreads`
  argument, or from `rxode2::getRxThreads()` when unspecified) against the
  total core count, and aborts with a clear message before evaluating
  anything if the product would exceed it.
* New `resolveRxThreads(workers, rxThreads)` resolves the effective rxode2
  thread count for a given `workers`/`rxThreads` combination.
* `.plap()` gained an `rxThreads` argument that propagates the resolved
  thread count into every task, whether it runs in the main process or a
  `multisession` worker.

```

- [ ] **Step 4: Commit**

```bash
git add DESCRIPTION NEWS.md
git commit -m "nlmixr2utils 0.3: worker/rxode2-thread oversubscription guard"
```

---

# Part B — `nlmixr2boot`

**Precondition:** confirm `nlmixr2boot` loads the local `nlmixr2utils`
checkout from Part A before starting (see the environment check at the top
of this plan). If `nlmixr2boot`'s tests are run via `devtools::load_all()`
in its own repo, `nlmixr2utils::` calls resolve against whatever
`nlmixr2utils` is installed in the R library — reinstall the local
`nlmixr2utils` checkout first if needed:

Run: `Rscript -e "devtools::install(pkg = 'C:/Users/justin/Documents/GitHub/nlmixr2utils', quiet = TRUE, upgrade = 'never')"`

### Task 7: Add `rxThreads` to `runBootstrap()` and `modelBootstrap()` signatures and wiring

**Files:**
- Modify: `R/bootstrap.R:831-846` (`runBootstrap()` signature)
- Modify: `R/bootstrap.R:871-898` (the two `modelBootstrap()` call sites inside `runBootstrap()`)
- Modify: `R/bootstrap.R:1144-1154` (`modelBootstrap()` signature)
- Modify: `R/bootstrap.R:1214-1252` (banner + `.withWorkerPlan()`/`.plap()` call site)
- Test: `tests/testthat/test-bootstrap.R`

- [ ] **Step 1: Write the failing test**

Add to `tests/testthat/test-bootstrap.R`, inside the `withr::with_tempdir({
... })` integration block, right after the existing
`"runBootstrap: workers=NULL and workers=1 produce same structure"` test:

```r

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
      c("seed", "results", "summary", "model", "outputDir", "timestamp")
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap: prints the effective workers/rxThreads console line", {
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
      runBootstrap(fit, nboot = 2, restart = TRUE, workers = 1L, rxThreads = 1L),
      "Workers"
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })

  test_that("runBootstrap: workers * rxThreads exceeding cores aborts", {
    skip_if_not_installed("future")
    totalCores <- future::availableCores()
    skip_if(is.na(totalCores), "total core count could not be determined")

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

    expect_error(
      suppressMessages(runBootstrap(
        fit,
        nboot = 2,
        restart = TRUE,
        workers = totalCores,
        rxThreads = totalCores
      ))
    )

    lapply(
      list.files("./", pattern = "^fit_boot_[0-9]+$", full.names = TRUE),
      function(x) unlink(x, recursive = TRUE, force = TRUE)
    )
  })
```

- [ ] **Step 2: Run the tests to verify they fail**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2boot
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-bootstrap.R')"
```
Expected: FAIL on all three new tests — `unused argument (rxThreads = ...)`
from `runBootstrap()`.

- [ ] **Step 3: Add `rxThreads` to `runBootstrap()`'s signature**

In `R/bootstrap.R`, change (current lines 831–846):

```r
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
  workers = NULL
) {
```

to:

```r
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
```

- [ ] **Step 4: Pass `rxThreads` through both `modelBootstrap()` call sites**

In `R/bootstrap.R`, change (current lines 871–883, the `performStrat`
branch):

```r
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
        workers = workers
      ) # multiple models
```

to:

```r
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
```

and (current lines 887–898, the `else` branch):

```r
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
        workers = workers
      ) # multiple models
```

to:

```r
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
```

- [ ] **Step 5: Add `rxThreads` to `modelBootstrap()`'s signature**

In `R/bootstrap.R`, change (current lines 1144–1154):

```r
modelBootstrap <- function(
  fit,
  nboot = 100,
  nSampIndiv = NULL,
  stratVar,
  pvalues = NULL,
  restart = FALSE,
  fitName = "fit",
  outputDir = NULL,
  workers = NULL
) {
```

to:

```r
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
```

- [ ] **Step 6: Resolve `rxThreads`, extend the banner, and wire it into `.withWorkerPlan()`/`.plap()`**

In `R/bootstrap.R`, change the banner block (current lines 1214–1246):

```r
  # -- Startup banner ---------------------------------------------------------
  worker_desc <- if (is.null(workers)) {
    # nolint: object_usage_linter.
    "sequential (using current future::plan())"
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
    "i" = "Run directory     : {output_dir}"
  ))
  cli::cli_rule()
```

to:

```r
  # -- Startup banner ---------------------------------------------------------
  effective_rx_threads <- nlmixr2utils::resolveRxThreads(workers, rxThreads)
  worker_desc <- if (is.null(workers)) {
    # nolint: object_usage_linter.
    "sequential (using current future::plan())"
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
```

Then change the `.withWorkerPlan()`/`.plap()` call site (current lines
1251–1253):

```r
  if (length(pending_indices) > 0L) {
    nlmixr2utils::.withWorkerPlan(workers, {
      nlmixr2utils::.plap(
```

to:

```r
  if (length(pending_indices) > 0L) {
    nlmixr2utils::.withWorkerPlan(workers, rxThreads = effective_rx_threads, {
      nlmixr2utils::.plap(
```

and, further down, the `.plap()` call's closing (current lines 1321–1325):

```r
        },
        .label = function(orig_idx) {
          paste0("replicate ", orig_idx, "/", nboot)
        }
      )
    })
  }
```

to:

```r
        },
        rxThreads = effective_rx_threads,
        .label = function(orig_idx) {
          paste0("replicate ", orig_idx, "/", nboot)
        }
      )
    })
  }
```

- [ ] **Step 7: Run the tests to verify they pass**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2boot
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-bootstrap.R')"
```
Expected: PASS, all tests in the file green (this run also re-validates
every pre-existing `runBootstrap()`/`modelBootstrap()` test from prior
sessions still passes with the new parameter present but unused).

- [ ] **Step 8: Commit**

```bash
git add R/bootstrap.R tests/testthat/test-bootstrap.R
git commit -m "Add rxThreads to runBootstrap()/modelBootstrap()"
```

---

### Task 8: Roxygen docs and `nlmixr2utils` dependency floor

**Files:**
- Modify: `R/bootstrap.R:747-752` (the `@param workers` roxygen block on `runBootstrap()`)
- Modify: `DESCRIPTION:26` (`nlmixr2utils (>= 0.2)` → `nlmixr2utils (>= 0.3)`)
- Modify: `man/runBootstrap.Rd` (regenerated)

- [ ] **Step 1: Add `@param rxThreads` to `runBootstrap()`'s roxygen**

In `R/bootstrap.R`, change (current lines 747–752):

```r
#' @param workers integer or \code{NULL}; number of parallel workers to use
#'   when fitting bootstrap replicates.  When \code{NULL} (default), the
#'   current \code{future} plan is used unchanged.  A positive integer
#'   temporarily switches to a \code{multisession} plan with that many workers
#'   for the duration of the bootstrap run.
#'
#' @author Vipul Mann, Matthew Fidler
```

to:

```r
#' @param workers integer or \code{NULL}; number of parallel workers to use
#'   when fitting bootstrap replicates.  When \code{NULL} (default), the
#'   current \code{future} plan is used unchanged.  A positive integer
#'   temporarily switches to a \code{multisession} plan with that many workers
#'   for the duration of the bootstrap run.
#' @param rxThreads integer, \code{"auto"}, or \code{NULL}; number of rxode2
#'   OpenMP threads to use per worker while fitting bootstrap replicates.
#'   When \code{NULL} (default), the current \code{rxode2::getRxThreads()}
#'   value is used and applied consistently to every worker.  \code{"auto"}
#'   divides the total core count evenly across the effective number of
#'   workers.  \code{workers * rxThreads} must not exceed the machine's core
#'   count -- \code{runBootstrap()} aborts with an explanatory error before
#'   any fitting starts if it would, since each parallel worker is a separate
#'   process that runs its own independent rxode2 thread pool.
#'
#' @author Vipul Mann, Matthew Fidler
```

- [ ] **Step 2: Bump the `nlmixr2utils` dependency floor**

In `DESCRIPTION`, change line 26 from `    nlmixr2utils (>= 0.2),` to
`    nlmixr2utils (>= 0.3),` (the new `resolveRxThreads()` export and the
`rxThreads` parameters on `.withWorkerPlan()`/`.plap()` require it).

- [ ] **Step 3: Regenerate man pages**

Run: `Rscript -e "devtools::document(quiet = TRUE)"` from
`C:\Users\justin\Documents\GitHub\nlmixr2boot`

Check `git diff man/runBootstrap.Rd`: should show the new `\item{rxThreads}`
entry. As in prior sessions in this codebase, revert any unrelated
`DESCRIPTION`/`NAMESPACE` reformatting from a newer local `roxygen2` (check
`git diff DESCRIPTION NAMESPACE` — only the intentional `nlmixr2utils (>=
0.3)` line from Step 2 should be new in `DESCRIPTION`; `NAMESPACE` should
show no diff at all since no new exports were added in `nlmixr2boot`
itself this task).

- [ ] **Step 4: Commit**

```bash
git add R/bootstrap.R DESCRIPTION man/runBootstrap.Rd
git commit -m "Document rxThreads and bump nlmixr2utils dependency floor"
```

---

### Task 9: Vignette update

**Files:**
- Modify: `vignettes/runBootstrap.Rmd` (add a subsection near "9. Parallel execution")

- [ ] **Step 1: Locate the insertion point**

Run: `grep -n "### 9. Parallel execution" vignettes/runBootstrap.Rmd` to
confirm the current line number of that section header (it was at line 226
as of the last edit to this vignette; confirm it is still there before
editing, since a `grep -n` match makes this a verified rather than assumed
line number).

- [ ] **Step 2: Add the new subsection**

Insert immediately after the existing "9. Parallel execution" section's
closing `---` separator (i.e. right before "### 10. Bootstrap diagnostic
plot"):

```markdown
### 9b. Controlling rxode2 threads alongside `workers`

Each parallel `workers` process runs its own independent rxode2 OpenMP
thread pool -- it does not inherit the main session's thread setting.
Combining `workers > 1` with an unconstrained rxode2 thread count can
request far more OS threads than the machine actually has. `runBootstrap()`
checks this before starting: effective `workers` times effective rxode2
threads per worker must not exceed the total core count, or the call
aborts with an explanatory error before any fitting happens.

```{r rxthreads-guard, error = TRUE}
future::availableCores() # total cores on this machine

# Deliberately request more threads than the machine has:
tryCatch(
  runBootstrap(
    fit,
    nboot = 2,
    restart = TRUE,
    workers = future::availableCores(),
    rxThreads = future::availableCores()
  ),
  error = function(e) cli::cli_alert_danger(conditionMessage(e))
)
```

Use `rxThreads` to control the per-worker thread count explicitly -- for
example, `rxThreads = 1` when parallelizing across many `workers`, so each
worker uses exactly one rxode2 thread and the product stays at or under the
core count:

```{r rxthreads-explicit, message = FALSE}
boot_result_mt <- withr::with_tempdir({
  runBootstrap(
    fit,
    nboot      = 4,
    restart    = TRUE,
    workers    = 2L,
    rxThreads  = 1L
  )
})
```

`rxThreads = NULL` (the default) leaves rxode2's thread setting as it
currently is and applies that same value consistently to every worker;
`rxThreads = "auto"` divides the total core count evenly across the
effective number of workers.

---

```

- [ ] **Step 3: Render the vignette to verify it builds**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); rmarkdown::render('vignettes/runBootstrap.Rmd', output_dir = tempdir(), quiet = TRUE)"`
Expected: completes without error; the rendered HTML shows the
`future::availableCores()` count, the caught-and-printed error from the
oversubscription attempt, and the successful `workers = 2L, rxThreads = 1L`
run.

- [ ] **Step 4: Commit**

```bash
git add vignettes/runBootstrap.Rmd
git commit -m "Document rxThreads in the runBootstrap vignette"
```

---

### Task 10: Version bump and NEWS

**Files:**
- Modify: `DESCRIPTION:3` (`Version: 0.3` → `Version: 0.4`)
- Modify: `NEWS.md`

- [ ] **Step 1: Bump the version**

In `DESCRIPTION`, change line 3 from `Version: 0.3` to `Version: 0.4`.

- [ ] **Step 2: Add the NEWS.md entry**

Add at the top of `NEWS.md`, above the existing `# nlmixr2boot 0.3` entry:

```markdown
# nlmixr2boot 0.4

* `runBootstrap()` (and `modelBootstrap()`) gained an `rxThreads` argument
  giving explicit, independent control over the number of rxode2 OpenMP
  threads used per parallel `workers` process. `workers * rxThreads` is
  checked against the machine's core count before any fitting starts, and
  the call aborts with an explanatory error if it would be exceeded --
  each parallel worker runs its own independent rxode2 thread pool, so an
  unconstrained combination could otherwise request far more OS threads
  than the machine has. Requires `nlmixr2utils (>= 0.3)`.

```

- [ ] **Step 3: Commit**

```bash
git add DESCRIPTION NEWS.md
git commit -m "nlmixr2boot 0.4: rxThreads control and oversubscription guard"
```

---

# Part C — `nlmixr2scm`

**Precondition:** same as Part B — confirm the local `nlmixr2utils`
checkout from Part A is what's loaded/installed before starting.

### Task 11: Add `rxThreads` to `runSCM()`'s signature and `.withWorkerPlan()` call

**Files:**
- Modify: `R/scm.R:216-249` (`runSCM()` signature)
- Modify: `R/scm.R:477` (`.withWorkerPlan()` call)
- Test: `tests/testthat/test-scm.R`

- [ ] **Step 1: Check the existing test file's fit-fixture pattern**

Run: `grep -n "^test_that\|nlmixr2(" tests/testthat/test-scm.R | head -30`
from `C:\Users\justin\Documents\GitHub\nlmixr2scm` to find an existing test
that builds a `fit` object and calls `runSCM()`, so Step 2 below can reuse
the same model/fit-construction pattern already established in this file
rather than inventing a new one.

- [ ] **Step 2: Write the failing test**

Add to `tests/testthat/test-scm.R` (place it near the other `workers`-related
tests if any exist per the Step 1 search; otherwise add near the end of the
file, inside whatever `withr::with_tempdir({...})` / fit-fixture block the
existing integration tests use):

```r

test_that("runSCM: rxThreads is accepted", {
  skip_if_not_installed("rxode2")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- log(c(0, 2.7, 100))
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
  suppressMessages(suppressWarnings(
    fit <- nlmixr2est::nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 10)
    )
  ))

  expect_no_error(
    formals(runSCM)$rxThreads
  )
  expect_true("rxThreads" %in% names(formals(runSCM)))
})

test_that("runSCM: prints the effective workers/rxThreads console line", {
  skip_if_not_installed("rxode2")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- log(c(0, 2.7, 100))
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
  suppressMessages(suppressWarnings(
    fit <- nlmixr2est::nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 10)
    )
  ))

  expect_message(
    suppressWarnings(runSCM(
      fit,
      varsVec = c("ka"),
      covarsVec = c("WT"),
      confirm = FALSE,
      saveModels = FALSE,
      workers = 1L,
      rxThreads = 1L
    )),
    "Workers"
  )
})

test_that("runSCM: workers * rxThreads exceeding cores aborts", {
  skip_if_not_installed("future")
  totalCores <- future::availableCores()
  skip_if(is.na(totalCores), "total core count could not be determined")
  skip_if_not_installed("rxode2")

  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- log(c(0, 2.7, 100))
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
  suppressMessages(suppressWarnings(
    fit <- nlmixr2est::nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 10)
    )
  ))

  expect_error(
    suppressMessages(runSCM(
      fit,
      varsVec = c("ka"),
      covarsVec = c("WT"),
      confirm = FALSE,
      saveModels = FALSE,
      workers = totalCores,
      rxThreads = totalCores
    ))
  )
})
```

- [ ] **Step 3: Run the tests to verify they fail**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2scm
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"
```
Expected: FAIL — `rxThreads` not in `formals(runSCM)`, and
`unused argument (rxThreads = ...)` on the other two tests.

- [ ] **Step 4: Add `rxThreads` to `runSCM()`'s signature**

In `R/scm.R`, change (current lines 216–249):

```r
runSCM <- function(
  fit,
  varsVec = NULL,
  covarsVec = NULL,
  pVal = list(fwd = 0.05, bck = 0.01),
  catvarsVec = NULL,
  pairsVec = NULL,
  shapes = "power",
  customShapes = NULL,
  centers = NULL,
  inits = list(),
  missingToken = NA,
  includedRelations = NULL,
  data = NULL,
  catCutoff = 0.05,
  outputDir = NULL,
  saveModels = TRUE,
  verbose = FALSE,
  control = NULL,
  print = 100,
  searchType = c("scm", "forward", "backward"),
  restart = FALSE,
  workers = NULL,
  confirm = TRUE,
  profileInit = FALSE,
  profileInitOnStall = TRUE,
  stallTol = 0,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  retryOFVTolerance = NULL,
  retryFailOnExhaustion = FALSE
) {
```

to:

```r
runSCM <- function(
  fit,
  varsVec = NULL,
  covarsVec = NULL,
  pVal = list(fwd = 0.05, bck = 0.01),
  catvarsVec = NULL,
  pairsVec = NULL,
  shapes = "power",
  customShapes = NULL,
  centers = NULL,
  inits = list(),
  missingToken = NA,
  includedRelations = NULL,
  data = NULL,
  catCutoff = 0.05,
  outputDir = NULL,
  saveModels = TRUE,
  verbose = FALSE,
  control = NULL,
  print = 100,
  searchType = c("scm", "forward", "backward"),
  restart = FALSE,
  workers = NULL,
  rxThreads = NULL,
  confirm = TRUE,
  profileInit = FALSE,
  profileInitOnStall = TRUE,
  stallTol = 0,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  retryOFVTolerance = NULL,
  retryFailOnExhaustion = FALSE
) {
```

- [ ] **Step 5: Resolve `rxThreads` and pass it to `.withWorkerPlan()`**

In `R/scm.R`, change the `.withWorkerPlan()` call opening (current line
477):

```r
  nlmixr2utils::.withWorkerPlan(workers, {
```

to:

```r
  effective_rx_threads <- nlmixr2utils::resolveRxThreads(workers, rxThreads)
  nlmixr2utils::.withWorkerPlan(workers, rxThreads = effective_rx_threads, {
```

- [ ] **Step 6: Run the tests to verify they pass**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2scm
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"
```
Expected: PASS on all three new tests (the "workers * rxThreads exceeding
cores" test now aborts for the right reason, from `.withWorkerPlan()`'s
guard).

- [ ] **Step 7: Commit**

```bash
git add R/scm.R tests/testthat/test-scm.R
git commit -m "Add rxThreads to runSCM()"
```

---

### Task 12: Thread `rxThreads` through `forwardSearch()` and `backwardSearch()`

**Files:**
- Modify: `R/scm.R:2397-2417` (`forwardSearch()` signature)
- Modify: `R/scm.R:2687-2708` (`backwardSearch()` signature)
- Modify: `R/scm.R:480-522` (the `searchType == "scm"` branch's two calls, inside `runSCM()`)
- Modify: `R/scm.R:538-558` (the `searchType == "forward"` branch's call)
- Modify: `R/scm.R:573-592` (the `searchType == "backward"` branch's call)

This task only threads the parameter through function signatures and call
sites — the two `.fitCandidatePairs()` call sites *inside*
`forwardSearch()`/`backwardSearch()` are updated in Task 13, along with a
test that actually exercises thread propagation all the way down (this
task alone has no independently-testable behavior change, since
`.fitCandidatePairs()` doesn't accept `rxThreads` yet).

- [ ] **Step 1: Add `rxThreads` to `forwardSearch()`'s signature**

In `R/scm.R`, change (current lines 2397–2417):

```r
forwardSearch <- function(
  pairs,
  fit,
  data,
  pVal = 0.05,
  outputDir,
  restart = FALSE,
  saveModels = TRUE,
  verbose = FALSE,
  control = NULL,
  print = 100,
  profileInit = FALSE,
  profileInitOnStall = TRUE,
  stallTol = 0,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  retryOFVTolerance = NULL,
  retryFailOnExhaustion = FALSE
) {
```

to:

```r
forwardSearch <- function(
  pairs,
  fit,
  data,
  pVal = 0.05,
  outputDir,
  restart = FALSE,
  saveModels = TRUE,
  verbose = FALSE,
  control = NULL,
  print = 100,
  profileInit = FALSE,
  profileInitOnStall = TRUE,
  stallTol = 0,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  retryOFVTolerance = NULL,
  retryFailOnExhaustion = FALSE,
  rxThreads = NULL
) {
```

- [ ] **Step 2: Add `rxThreads` to `backwardSearch()`'s signature**

In `R/scm.R`, change (current lines 2687–2708):

```r
backwardSearch <- function(
  pairs,
  fitorig,
  fitupdated,
  data,
  pVal = 0.01,
  reFitCovars = FALSE,
  context_pairs = NULL,
  includedRelations = NULL,
  outputDir,
  restart = FALSE,
  saveModels = TRUE,
  verbose = FALSE,
  control = NULL,
  print = 100,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  retryOFVTolerance = NULL,
  retryFailOnExhaustion = FALSE
) {
```

to:

```r
backwardSearch <- function(
  pairs,
  fitorig,
  fitupdated,
  data,
  pVal = 0.01,
  reFitCovars = FALSE,
  context_pairs = NULL,
  includedRelations = NULL,
  outputDir,
  restart = FALSE,
  saveModels = TRUE,
  verbose = FALSE,
  control = NULL,
  print = 100,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  retryOFVTolerance = NULL,
  retryFailOnExhaustion = FALSE,
  rxThreads = NULL
) {
```

- [ ] **Step 3: Pass `rxThreads` from `runSCM()`'s `searchType == "scm"` branch**

In `R/scm.R`, change the two calls inside the `if (searchType == "scm")`
block (current lines 480–522):

```r
      resFwd <- forwardSearch(
        pairs,
        fit,
        data,
        pVal = pVal$fwd,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        profileInit = profileInit,
        profileInitOnStall = profileInitOnStall,
        stallTol = stallTol,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion
      )
      resBck <- backwardSearch(
        pairs,
        fitorig = fit,
        fitupdated = resFwd[[1]],
        data = data,
        pVal = pVal$bck,
        reFitCovars = FALSE,
        context_pairs = resFwd[[3]],
        includedRelations = included_pairs,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion
      )
```

to (adding `rxThreads = effective_rx_threads` at the end of each call's
argument list):

```r
      resFwd <- forwardSearch(
        pairs,
        fit,
        data,
        pVal = pVal$fwd,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        profileInit = profileInit,
        profileInitOnStall = profileInitOnStall,
        stallTol = stallTol,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion,
        rxThreads = effective_rx_threads
      )
      resBck <- backwardSearch(
        pairs,
        fitorig = fit,
        fitupdated = resFwd[[1]],
        data = data,
        pVal = pVal$bck,
        reFitCovars = FALSE,
        context_pairs = resFwd[[3]],
        includedRelations = included_pairs,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion,
        rxThreads = effective_rx_threads
      )
```

- [ ] **Step 4: Pass `rxThreads` from `runSCM()`'s `searchType == "forward"` branch**

In `R/scm.R`, change the call inside the `else if (searchType ==
"forward")` block (current lines 538–558):

```r
      resFwd <- forwardSearch(
        pairs,
        fit,
        data,
        pVal = pVal$fwd,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        profileInit = profileInit,
        profileInitOnStall = profileInitOnStall,
        stallTol = stallTol,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion
      )
      data <- NULL # release temporary SCM dataset
      .printFinalSCMSummary(
        resFwd[[2]],
```

to:

```r
      resFwd <- forwardSearch(
        pairs,
        fit,
        data,
        pVal = pVal$fwd,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        profileInit = profileInit,
        profileInitOnStall = profileInitOnStall,
        stallTol = stallTol,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion,
        rxThreads = effective_rx_threads
      )
      data <- NULL # release temporary SCM dataset
      .printFinalSCMSummary(
        resFwd[[2]],
```

(Note: this specific `pairs`/`fit`/`data`/... call signature is identical
in text to the one in Step 3's `forwardSearch()` call — they are two
separate call sites in two separate `if`/`else if` branches, both need the
same one-line addition. Do not skip this step because Step 3 "looks the
same"; confirm with `grep -n "resFwd <- forwardSearch" R/scm.R` that there
are multiple matches before editing, and edit each one found.)

- [ ] **Step 5: Pass `rxThreads` from `runSCM()`'s `searchType == "backward"` branch**

In `R/scm.R`, change the call inside the trailing `else` block (current
lines 573–592):

```r
      resBck <- backwardSearch(
        pairs,
        fitorig = fit,
        data = data,
        pVal = pVal$bck,
        reFitCovars = TRUE,
        includedRelations = included_pairs,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion
      )
```

to:

```r
      resBck <- backwardSearch(
        pairs,
        fitorig = fit,
        data = data,
        pVal = pVal$bck,
        reFitCovars = TRUE,
        includedRelations = included_pairs,
        outputDir = outputDir,
        restart = restart,
        saveModels = saveModels,
        verbose = verbose,
        control = control,
        print = print,
        maxRetries = maxRetries,
        maxDeltaOFV = maxDeltaOFV,
        retryPerturbSD = retryPerturbSD,
        retrySmallInit = retrySmallInit,
        retryOFVTolerance = retryOFVTolerance,
        retryFailOnExhaustion = retryFailOnExhaustion,
        rxThreads = effective_rx_threads
      )
```

- [ ] **Step 6: Confirm the package still loads (no test yet — Task 13 adds the propagation test)**

Run: `Rscript -e "devtools::load_all(quiet = TRUE)"` from
`C:\Users\justin\Documents\GitHub\nlmixr2scm`
Expected: loads without error (this only verifies syntactic correctness —
`forwardSearch()`/`backwardSearch()` accept but do not yet use
`rxThreads`, since `.fitCandidatePairs()` doesn't take it until Task 13).

- [ ] **Step 7: Commit**

```bash
git add R/scm.R
git commit -m "Thread rxThreads through forwardSearch()/backwardSearch()"
```

---

### Task 13: Thread `rxThreads` into `.fitCandidatePairs()` and its `.plap()` call

**Files:**
- Modify: `R/scm.R:1863-1883` (`.fitCandidatePairs()` signature)
- Modify: `R/scm.R:2306-2308` (the `.plap()` call's closing, to add `rxThreads`)
- Modify: `R/scm.R:2504-2524` (the call from `forwardSearch()`)
- Modify: `R/scm.R:2908-2925` (the call from `backwardSearch()`)
- Test: `tests/testthat/test-scm.R`

- [ ] **Step 1: Write the failing test**

Add to `tests/testthat/test-scm.R`:

```r

test_that("runSCM: rxThreads propagates all the way to .fitCandidatePairs()", {
  skip_if_not_installed("rxode2")
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- log(c(0, 2.7, 100))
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
  suppressMessages(suppressWarnings(
    fit <- nlmixr2est::nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      est = "focei",
      control = list(print = 0, eval.max = 10)
    )
  ))

  threads_before <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(threads_before), add = TRUE)
  target <- if (threads_before == 1L) 2L else 1L

  seen <- new.env()
  seen$threads <- NULL
  testthat::local_mocked_bindings(
    .plap = function(X, FUN, ..., rxThreads = NULL, .label = NULL) {
      seen$threads <- rxThreads
      list()
    },
    .package = "nlmixr2utils"
  )

  suppressMessages(suppressWarnings(try(
    runSCM(
      fit,
      varsVec = c("ka"),
      covarsVec = c("WT"),
      confirm = FALSE,
      saveModels = FALSE,
      workers = 1L,
      rxThreads = target
    ),
    silent = TRUE
  )))

  expect_equal(seen$threads, target)
})
```

- [ ] **Step 2: Run the test to verify it fails**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2scm
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"
```
Expected: FAIL — `seen$threads` is `NULL` (never set), because
`.fitCandidatePairs()` doesn't pass `rxThreads` to `.plap()` yet.

- [ ] **Step 3: Add `rxThreads` to `.fitCandidatePairs()`'s signature**

In `R/scm.R`, change (current lines 1863–1883):

```r
.fitCandidatePairs <- function(
  pairs,
  base_ui,
  context_pairs = NULL,
  fit,
  data,
  pVal,
  stepIdx,
  add,
  control = NULL,
  print = 100,
  profileInit = FALSE,
  profileInitOnStall = TRUE,
  stallTol = 0,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  effective_tolerance = 0,
  retryFailOnExhaustion = FALSE
) {
```

to:

```r
.fitCandidatePairs <- function(
  pairs,
  base_ui,
  context_pairs = NULL,
  fit,
  data,
  pVal,
  stepIdx,
  add,
  control = NULL,
  print = 100,
  profileInit = FALSE,
  profileInitOnStall = TRUE,
  stallTol = 0,
  maxRetries = 3L,
  maxDeltaOFV = Inf,
  retryPerturbSD = 0.5,
  retrySmallInit = 0.01,
  effective_tolerance = 0,
  retryFailOnExhaustion = FALSE,
  rxThreads = NULL
) {
```

- [ ] **Step 4: Pass `rxThreads` to the `.plap()` call**

In `R/scm.R`, change the end of the `.plap()` call (current lines
2306–2308):

```r
      paste0(pairs$covar[i], " ~ ", pairs$var[i], sh)
    }
  )
```

to:

```r
      paste0(pairs$covar[i], " ~ ", pairs$var[i], sh)
    },
    rxThreads = rxThreads
  )
```

- [ ] **Step 5: Pass `rxThreads` from `forwardSearch()`'s call**

In `R/scm.R`, change (current lines 2504–2524):

```r
    results <- .fitCandidatePairs(
      pairs,
      base_ui,
      accepted_pairs,
      fit,
      data,
      pVal,
      stepIdx,
      add = TRUE,
      control = control,
      print = print,
      profileInit = profileInit,
      profileInitOnStall = profileInitOnStall,
      stallTol = stallTol,
      maxRetries = maxRetries,
      maxDeltaOFV = maxDeltaOFV,
      retryPerturbSD = retryPerturbSD,
      retrySmallInit = retrySmallInit,
      effective_tolerance = effective_tolerance,
      retryFailOnExhaustion = retryFailOnExhaustion
    )
```

to:

```r
    results <- .fitCandidatePairs(
      pairs,
      base_ui,
      accepted_pairs,
      fit,
      data,
      pVal,
      stepIdx,
      add = TRUE,
      control = control,
      print = print,
      profileInit = profileInit,
      profileInitOnStall = profileInitOnStall,
      stallTol = stallTol,
      maxRetries = maxRetries,
      maxDeltaOFV = maxDeltaOFV,
      retryPerturbSD = retryPerturbSD,
      retrySmallInit = retrySmallInit,
      effective_tolerance = effective_tolerance,
      retryFailOnExhaustion = retryFailOnExhaustion,
      rxThreads = rxThreads
    )
```

- [ ] **Step 6: Pass `rxThreads` from `backwardSearch()`'s call**

In `R/scm.R`, change (current lines 2908–2925):

```r
    results <- .fitCandidatePairs(
      pairs,
      base_ui,
      context_pairs,
      fit,
      data,
      pVal,
      stepIdx,
      add = FALSE,
      control = control,
      print = print,
      maxRetries = maxRetries,
      maxDeltaOFV = maxDeltaOFV,
      retryPerturbSD = retryPerturbSD,
      retrySmallInit = retrySmallInit,
      effective_tolerance = effective_tolerance,
      retryFailOnExhaustion = retryFailOnExhaustion
    )
```

to:

```r
    results <- .fitCandidatePairs(
      pairs,
      base_ui,
      context_pairs,
      fit,
      data,
      pVal,
      stepIdx,
      add = FALSE,
      control = control,
      print = print,
      maxRetries = maxRetries,
      maxDeltaOFV = maxDeltaOFV,
      retryPerturbSD = retryPerturbSD,
      retrySmallInit = retrySmallInit,
      effective_tolerance = effective_tolerance,
      retryFailOnExhaustion = retryFailOnExhaustion,
      rxThreads = rxThreads
    )
```

- [ ] **Step 7: Run the test to verify it passes**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2scm
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"
```
Expected: PASS on the new propagation test. The call as written
(`local_mocked_bindings(.plap = ..., .package = "nlmixr2utils")`) is
testthat's documented pattern for mocking a function in a *different*
package's namespace than the one under test -- appropriate here since
`nlmixr2scm` calls `nlmixr2utils::.plap(...)`, not its own `.plap`. If it
errors, report the exact error message rather than silently switching to a
different testing strategy, since getting cross-namespace mocking subtly
wrong (e.g. mocking the wrong copy of the function) would make the test
pass without actually verifying propagation.

- [ ] **Step 8: Run the full nlmixr2scm test suite**

Run:
```
cd C:/Users/justin/Documents/GitHub/nlmixr2scm
NOT_CRAN=true Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); devtools::test()"
```
Expected: 0 failures across `test-scm.R` and `test-parsing.R` — this is
where a regression from threading a new parameter through
`forwardSearch()`/`backwardSearch()`/`.fitCandidatePairs()` (three
functions with long, easy-to-mistype argument lists) would surface.

- [ ] **Step 9: Commit**

```bash
git add R/scm.R tests/testthat/test-scm.R
git commit -m "Thread rxThreads through .fitCandidatePairs() and .plap()"
```

---

### Task 14: Roxygen docs and `nlmixr2utils` dependency floor

**Files:**
- Modify: `R/scm.R:123-127` (the `@param workers` roxygen block on `runSCM()`)
- Modify: `DESCRIPTION:36` (`nlmixr2utils,` → `nlmixr2utils (>= 0.3),`)
- Modify: `man/runSCM.Rd` (regenerated)

- [ ] **Step 1: Add `@param rxThreads` to `runSCM()`'s roxygen**

In `R/scm.R`, change (current lines 123–127):

```r
#' @param workers integer or \code{NULL}; number of parallel workers to use
#'   when fitting candidate models.  When \code{NULL} (default), the current
#'   \code{future} plan is used unchanged.  A positive integer temporarily
#'   switches to a \code{multisession} plan with that many workers for the
#'   duration of the search.
```

to:

```r
#' @param workers integer or \code{NULL}; number of parallel workers to use
#'   when fitting candidate models.  When \code{NULL} (default), the current
#'   \code{future} plan is used unchanged.  A positive integer temporarily
#'   switches to a \code{multisession} plan with that many workers for the
#'   duration of the search.
#' @param rxThreads integer, \code{"auto"}, or \code{NULL}; number of rxode2
#'   OpenMP threads to use per worker while fitting candidate models.  When
#'   \code{NULL} (default), the current \code{rxode2::getRxThreads()} value
#'   is used and applied consistently to every worker.  \code{"auto"}
#'   divides the total core count evenly across the effective number of
#'   workers.  \code{workers * rxThreads} must not exceed the machine's core
#'   count -- \code{runSCM()} aborts with an explanatory error before any
#'   fitting starts if it would, since each parallel worker is a separate
#'   process that runs its own independent rxode2 thread pool.
```

- [ ] **Step 2: Add a version floor to the `nlmixr2utils` dependency**

In `DESCRIPTION`, change line 36 from `    nlmixr2utils,` to
`    nlmixr2utils (>= 0.3),` (previously unpinned; the new
`resolveRxThreads()` export and the `rxThreads` parameters require it).

- [ ] **Step 3: Regenerate man pages**

Run: `Rscript -e "devtools::document(quiet = TRUE)"` from
`C:\Users\justin\Documents\GitHub\nlmixr2scm`

Check `git diff man/runSCM.Rd`: should show the new `\item{rxThreads}`
entry. Revert any unrelated `DESCRIPTION`/`NAMESPACE` formatting churn as
in prior tasks — only the intentional `nlmixr2utils (>= 0.3)` line from
Step 2 should be new in `DESCRIPTION`.

- [ ] **Step 4: Commit**

```bash
git add R/scm.R DESCRIPTION man/runSCM.Rd
git commit -m "Document rxThreads and pin nlmixr2utils dependency floor"
```

---

### Task 15: Version bump and NEWS

**Files:**
- Modify: `DESCRIPTION:3` (`Version: 0.3` → `Version: 0.4`)
- Modify: `NEWS.md`

- [ ] **Step 1: Check current NEWS.md format**

Run: `Rscript -e "cat(readLines('NEWS.md', n = 5), sep = '\n')"` from
`C:\Users\justin\Documents\GitHub\nlmixr2scm` to confirm heading style
before adding a new entry.

- [ ] **Step 2: Bump the version**

In `DESCRIPTION`, change line 3 from `Version: 0.3` to `Version: 0.4`.

- [ ] **Step 3: Add the NEWS.md entry**

Add at the top of `NEWS.md`:

```markdown
# nlmixr2scm 0.4

* `runSCM()` gained an `rxThreads` argument giving explicit, independent
  control over the number of rxode2 OpenMP threads used per parallel
  `workers` process. `workers * rxThreads` is checked against the
  machine's core count before any candidate fitting starts, and the call
  aborts with an explanatory error if it would be exceeded -- each
  parallel worker runs its own independent rxode2 thread pool, so an
  unconstrained combination could otherwise request far more OS threads
  than the machine has. Requires `nlmixr2utils (>= 0.3)`.

```

- [ ] **Step 4: Commit**

```bash
git add DESCRIPTION NEWS.md
git commit -m "nlmixr2scm 0.4: rxThreads control and oversubscription guard"
```

---

## Final verification (all three repos)

- [ ] **Run the full test suite in each repo, in dependency order:**

```bash
cd C:/Users/justin/Documents/GitHub/nlmixr2utils
Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); devtools::test()"

cd C:/Users/justin/Documents/GitHub/nlmixr2boot
Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); devtools::test()"

cd C:/Users/justin/Documents/GitHub/nlmixr2scm
Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); devtools::test()"
```

Expected: 0 failures in all three.

- [ ] **Confirm no unrelated files were changed:**

```bash
cd C:/Users/justin/Documents/GitHub/nlmixr2utils && git status --short
cd C:/Users/justin/Documents/GitHub/nlmixr2boot && git status --short
cd C:/Users/justin/Documents/GitHub/nlmixr2scm && git status --short
```

Expected: clean working tree in all three (everything committed in Tasks
1–15), no stray tooling-churn files left uncommitted or unreverted.
