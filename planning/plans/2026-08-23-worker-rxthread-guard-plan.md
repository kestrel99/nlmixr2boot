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
(revised 2026-08-23 after critical review — this plan reflects the revised
design, not the original draft).

**This is a revision of an earlier version of this plan.** A critical
review (`planning/plans/2026-08-23-worker-rxthread-guard-plan-review.md`)
found three blocking design bugs and seven required changes in the
original. All are incorporated below:

1. **Guard ceiling and scope, corrected.** The guard now uses
   `parallel::detectCores()` (true physical/logical cores) instead of
   `future::availableCores()` (policy-adjustable — confirmed by
   reproduction: drops from 32 to 2 under `_R_CHECK_LIMIT_CORES_=true`,
   while `rxode2` ignores that same variable) as its ceiling, and the
   abort check is **skipped entirely when `effectiveWorkers <= 1`** —
   matching the spec's non-goal that single-process runs are unaffected.
2. **Propagation, corrected.** `.withWorkerPlan()` now broadcasts the
   resolved thread count to every worker in the plan itself (best-effort,
   via a warm-up dispatch), not only to callers that separately wire
   `rxThreads` into their own `.plap()` calls — closing the gap for
   `nlmixr2sir`/`nlmixr2llp`/`nlmixr2sse`, none of which are otherwise
   touched in this round.
3. **`.plap()` state leak, corrected.** Each task now captures, sets, and
   restores its own worker's thread count via `on.exit()`, instead of
   setting it once with no restoration.
4. `resolveRxThreads()` now validates `workers` too, not only `rxThreads`.
5. The guard's product is computed as `double` to avoid integer overflow.
6. `rxThreads` is **appended** (not inserted after `workers`) on
   `nlmixr2scm`'s four affected signatures, to preserve positional-call
   compatibility (`nlmixr2boot`'s two signatures were unaffected — `workers`
   was already their last parameter).
7. All "Run:" commands set environment variables via `Sys.setenv()` inside
   the R expression, not via a shell-level `VAR=value` prefix (which is
   POSIX-only and does not work under PowerShell).
8. Oversubscription tests mock `.resolveTotalCores()` to a small fixed
   value instead of depending on the real test machine's core count or
   spawning dozens of real worker processes.
9. `nlmixr2scm` propagation tests use two separate `searchType = "forward"`
   / `"backward"` calls instead of relying on the combined `"scm"` search
   type (which can legitimately skip the backward `.plap()` call entirely
   when a mocked forward result accepts nothing), and no longer swallow
   errors with `try(silent = TRUE)`.
10. A **Breaking-change note** is added: any existing `workers > 1` /
    `workers = "auto"` call that doesn't also set `rxThreads` will now,
    on most real multi-core machines, abort where it previously ran
    silently oversubscribed. This is the intended effect of the guard, not
    a bug — but it must be documented, and every existing test using such
    values must be audited (not just the one test flagged in the original
    plan).
11. Final verification adds `devtools::check()` on all three repos and a
    manual run under `_R_CHECK_LIMIT_CORES_=true` to directly confirm fix
    #1.

---

## Repo map

| Repo | Path | Role |
|---|---|---|
| `nlmixr2utils` | `C:\Users\justin\Documents\GitHub\nlmixr2utils` | Implements the guard, `resolveRxThreads()`, and `rxThreads` propagation |
| `nlmixr2boot` | `C:\Users\justin\Documents\GitHub\nlmixr2boot` | Consumer: `runBootstrap()` / `modelBootstrap()` |
| `nlmixr2scm` | `C:\Users\justin\Documents\GitHub\nlmixr2scm` | Consumer: `runSCM()` / `forwardSearch()` / `backwardSearch()` / `.fitCandidatePairs()` |

**Not in scope:** `nlmixr2sir`, `nlmixr2llp`, `nlmixr2sse` all call
`nlmixr2utils::.withWorkerPlan()` today but were not requested for this
round. They inherit the guard and best-effort thread-count broadcast
automatically once `nlmixr2utils` is updated (Tasks 1–6), with no code
changes on their part — but they are not tested here, and don't get their
own `rxThreads` argument (their users cannot yet set it explicitly). Flag
this to the user as a candidate follow-up after this plan lands; do not
expand today's task list to include them without being asked.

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

**Shell note:** every "Run:" command below is a single `Rscript -e "..."`
call with any environment variables set via `Sys.setenv()` *inside* the R
expression. This works identically whether the command is executed via the
Bash tool (Git Bash / POSIX `sh`) or the PowerShell tool — do not add a
shell-level `VAR=value` prefix to any of them.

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

`.resolveEffectiveWorkers()` is `@export`ed despite the dot-prefixed name —
matching the existing convention `.validateWorkers`/`.withWorkerPlan`/
`.plap` already use in this package — so `nlmixr2boot`/`nlmixr2scm` can
report the true effective worker count (reflecting an ambient plan) in
their own status output. `.resolveTotalCores()` stays internal (`@noRd`);
nothing outside `nlmixr2utils` needs it directly.

**`.resolveTotalCores()` uses `parallel::detectCores()` as its primary
source, not `future::availableCores()`.** This was the root cause of
Blocking Issue 1 in the review: `future::availableCores()` is
policy-adjustable (it honors `_R_CHECK_LIMIT_CORES_`, `options(mc.cores=)`,
and HPC scheduler limits) and can report far fewer cores than the machine
actually has, while `rxode2` does not respect any of those — reproduced
directly:

```r
parallel::detectCores()                                    # 32 (real)
future::availableCores()                                   # 32 (normal)
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "true")
future::availableCores()                                   # 2  (policy-shrunk)
```

Using the shrunk value as the oversubscription ceiling would make even a
single-process sequential run falsely abort under CRAN-check-like
conditions — exactly what the design's non-goals say must not happen.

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

test_that(".resolveTotalCores: uses parallel::detectCores(), not a policy-shrunk value", {
  real_cores <- parallel::detectCores()
  skip_if(is.na(real_cores), "parallel::detectCores() could not be determined")
  skip_if_not_installed("future")

  old_env <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA)
  on.exit(
    if (is.na(old_env)) {
      Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
    } else {
      Sys.setenv("_R_CHECK_LIMIT_CORES_" = old_env)
    },
    add = TRUE
  )
  Sys.setenv("_R_CHECK_LIMIT_CORES_" = "true")

  # .resolveTotalCores() must report the real core count, not the
  # policy-shrunk future::availableCores() value.
  expect_equal(.cur$.resolveTotalCores(), as.integer(real_cores))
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
#' @examples
#' .resolveEffectiveWorkers(4L)
#' .resolveEffectiveWorkers(NULL)
#' @export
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
#' Deliberately uses \code{parallel::detectCores()} (the true physical/
#' logical core count) rather than \code{future::availableCores()}, which
#' is policy-adjustable (honors \code{_R_CHECK_LIMIT_CORES_},
#' \code{options(mc.cores=)}, and HPC scheduler allocations) and can report
#' far fewer cores than the machine actually has -- \code{rxode2} does not
#' respect any of those, so checking against a policy-shrunk value produces
#' false-positive guard failures.
#'
#' @return integer core count, or \code{NA_integer_} if it cannot be
#'   determined (the guard is skipped in that case rather than blocking on
#'   an unknown core count).
#' @noRd
.resolveTotalCores <- function() {
  n <- suppressWarnings(as.integer(parallel::detectCores()))
  if (!is.na(n) && n >= 1L) {
    return(n)
  }
  if (requireNamespace("future", quietly = TRUE)) {
    n <- suppressWarnings(as.integer(future::availableCores()))
    if (!is.na(n) && n >= 1L) {
      return(n)
    }
  }
  NA_integer_
}
```

- [ ] **Step 4: Regenerate NAMESPACE**

Run: `Rscript -e "devtools::document(quiet = TRUE)"`

Check `git diff NAMESPACE`: should add exactly one new line,
`export(.resolveEffectiveWorkers)` (`.resolveTotalCores()` is `@noRd`, so
it should NOT appear in `NAMESPACE`). Revert unrelated formatting churn as
in Task 1 Step 4.

- [ ] **Step 5: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add R/utils.R NAMESPACE tests/testthat/test-utils.R
git commit -m "Add .resolveEffectiveWorkers()/.resolveTotalCores(); use detectCores() as the oversubscription ceiling"
```

---

### Task 3: `resolveRxThreads()` (exported, validates both arguments)

**Files:**
- Modify: `R/utils.R` (add after `.resolveTotalCores()` from Task 2)
- Test: `tests/testthat/test-utils.R`

**Validates `workers` as well as `rxThreads`** — the review's Required
Change 4: without this, a caller with an invalid `workers` value could
reach `.resolveEffectiveWorkers()`'s `as.integer(workers)` coercion with
garbage input (silent `NA` + coercion warning) before ever getting a clean
validation error.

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

test_that("resolveRxThreads: rejects invalid workers before touching rxThreads", {
  expect_error(
    .cur$resolveRxThreads(workers = -1, rxThreads = NULL),
    "workers"
  )
  expect_error(
    .cur$resolveRxThreads(workers = "bad", rxThreads = 1L),
    "workers"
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
#' Validates \strong{both} arguments -- \code{workers} first, then
#' \code{rxThreads} -- so an invalid \code{workers} value is rejected
#' cleanly here rather than reaching \code{.resolveEffectiveWorkers()}'s
#' \code{as.integer()} coercion with garbage input.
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
  .validateWorkers(workers)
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
`export(resolveRxThreads)`, alongside the two exports from Tasks 1–2.
Revert any unrelated formatting churn as before.

- [ ] **Step 5: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS.

- [ ] **Step 6: Commit**

```bash
git add R/utils.R NAMESPACE tests/testthat/test-utils.R
git commit -m "Add resolveRxThreads(), validating both workers and rxThreads"
```

---

### Task 4: Add the oversubscription guard, broadcast propagation, and `rxThreads` to `.withWorkerPlan()`

**Files:**
- Modify: `R/utils.R:85-110` (the current `.withWorkerPlan()` function)
- Modify: `tests/testthat/test-utils.R:129-133` (one existing test needs its
  rationale comment updated — behavior is unchanged for this specific case,
  see Step 3)
- Modify: `tests/testthat/test-utils.R` (audit existing `workers = "auto"` /
  `workers = 2` tests for the new guard's effect — see Step 3b)
- Test: `tests/testthat/test-utils.R` (new tests)

**Guard scope, corrected from the original plan:** the abort check now
fires **only when `effectiveWorkers > 1`** — a single process cannot
oversubscribe by definition, and checking it anyway (the original plan's
bug) would abort ordinary sequential runs whenever the ambient
`rxode2::getRxThreads()` happens to exceed a policy-shrunk core count.

**Propagation, corrected from the original plan:** `.withWorkerPlan()` now
broadcasts the resolved thread count into every worker of the (newly
created or pre-existing ambient) plan itself, via a best-effort warm-up
dispatch, rather than relying solely on callers to separately pass
`rxThreads` to their own `.plap()` calls.

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-utils.R`, in the existing `.withWorkerPlan`
section (after the last existing test in that section, currently ending at
line 196 `})`):

```r

test_that(".withWorkerPlan: guard fires when workers * rxThreads exceeds cores (mocked)", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  testthat::local_mocked_bindings(.resolveTotalCores = function() 4L)

  expect_error(
    .cur$.withWorkerPlan(workers = 2L, rxThreads = 3L, expr = NULL),
    class = "rlang_error"
  )
})

test_that(".withWorkerPlan: guard does not fire when product is within cores (mocked)", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  testthat::local_mocked_bindings(.resolveTotalCores = function() 8L)

  expect_equal(
    .cur$.withWorkerPlan(workers = 2L, rxThreads = 3L, expr = 41 + 1),
    42
  )
})

test_that(".withWorkerPlan: guard is skipped for a single worker even if the product would exceed cores", {
  # This is the case the original design got wrong: effectiveWorkers <= 1
  # must never abort, regardless of rxThreads or the mocked core count --
  # a single process cannot oversubscribe by definition.
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  testthat::local_mocked_bindings(.resolveTotalCores = function() 2L)

  expect_equal(
    .cur$.withWorkerPlan(workers = 1L, rxThreads = 999L, expr = 1 + 1),
    2
  )
})

test_that(".withWorkerPlan: guard fires for an ambient parallel plan when workers = NULL (mocked)", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  testthat::local_mocked_bindings(.resolveTotalCores = function() 4L)

  future::plan("multisession", workers = 2L)

  expect_error(
    .cur$.withWorkerPlan(workers = NULL, rxThreads = 3L, expr = NULL),
    class = "rlang_error"
  )
})

test_that(".withWorkerPlan: prints the exact effective workers/threads/cores numbers", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  testthat::local_mocked_bindings(.resolveTotalCores = function() 8L)

  expect_message(
    .cur$.withWorkerPlan(workers = 2L, rxThreads = 3L, expr = NULL),
    "Workers.*2"
  )
  expect_message(
    .cur$.withWorkerPlan(workers = 2L, rxThreads = 3L, expr = NULL),
    "threads / worker.*3"
  )
  expect_message(
    .cur$.withWorkerPlan(workers = 2L, rxThreads = 3L, expr = NULL),
    "Cores available.*8"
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

test_that(".withWorkerPlan: broadcasts rxThreads into multisession workers", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()
  # Mock a generous core count so this test exercises broadcast behavior in
  # isolation from the guard -- workers=2 * target(<=2) must never trip the
  # abort here regardless of the real test machine's actual core count.
  testthat::local_mocked_bindings(.resolveTotalCores = function() 100L)

  target <- if (threads_before == 1L) 2L else 1L
  # A caller (like the un-migrated nlmixr2sir/nlmixr2llp/nlmixr2sse) that
  # never itself passes rxThreads to .plap()/future_lapply() should still
  # see workers running at the resolved thread count, via the broadcast.
  result <- .cur$.withWorkerPlan(
    workers = 2L,
    rxThreads = target,
    expr = future.apply::future_lapply(1:2, function(i) rxode2::getRxThreads())
  )

  expect_equal(unlist(result), c(target, target))
})

test_that(".withWorkerPlan: invalid workers is rejected before any plan change", {
  skip_if_not_installed("future")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)

  expect_error(.cur$.withWorkerPlan(workers = -1, rxThreads = 1L, expr = NULL))
  expect_equal(class(future::plan()), class(plan_before))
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
isn't installed rather than erroring, and the guard is skipped entirely
whenever `effectiveWorkers <= 1` — so this path stays safe either way.
Replace just the comment:

```r
test_that(".withWorkerPlan: NULL workers works without future installed", {
  # NULL still evaluates expr and returns its value; effectiveWorkers
  # resolves to 1L (not an error) when future isn't installed, and the
  # guard is skipped whenever effectiveWorkers <= 1, so this path stays
  # available either way.
  result <- .cur$.withWorkerPlan(NULL, "hello")
  expect_equal(result, "hello")
})
```

- [ ] **Step 3b: Audit every existing test that uses `workers = "auto"` or `workers = 2`**

This is the review's Blocking Issue 1 concern: on most real multi-core
machines, `workers = "auto"` resolves to `cores - 1` workers, and
`rxode2::getRxThreads()`'s own default is ~50% of cores — their product
will exceed `totalCores` on almost any machine with more than a couple of
cores, so any existing test that uses `workers = "auto"` or an explicit
`workers > 1` **without also setting `rxThreads`** will now abort where it
previously ran. Find every such test:

Run: `grep -n "withWorkerPlan(\"auto\"\|withWorkerPlan(2L\|withWorkerPlan(bad_workers" tests/testthat/test-utils.R`
from `C:\Users\justin\Documents\GitHub\nlmixr2utils`

For each match found (as of the plan being written, this includes the four
tests named `".withWorkerPlan: workers='auto' evaluates expr without
error"`, `".withWorkerPlan: workers='auto' returns expr value"`, and
`".withWorkerPlan: workers=2 restores original plan"` — confirm the exact
current set with the `grep` above rather than assuming this list is
complete), add an explicit `rxThreads = 1L` argument to the
`.withWorkerPlan()` call so the test's behavior no longer depends on the
test machine's core count or rxode2's ambient thread default. For example,
change:

```r
test_that(".withWorkerPlan: workers='auto' evaluates expr without error", {
  skip_if_not_installed("future")
  expect_no_error(.cur$.withWorkerPlan("auto", TRUE))
})
```

to:

```r
test_that(".withWorkerPlan: workers='auto' evaluates expr without error", {
  skip_if_not_installed("future")
  expect_no_error(.cur$.withWorkerPlan("auto", rxThreads = 1L, TRUE))
})
```

Apply the same `rxThreads = 1L` addition to each of the other matches from
the `grep` above (the `bad_workers` loop test does not need it — those
calls are expected to error on `workers` validation before `rxThreads`
would ever matter). Do not skip this step because "the guard tests already
cover the abort behavior" — this step is about the *pre-existing* tests
that must keep passing, not about testing the guard itself.

- [ ] **Step 4: Write the implementation**

Replace `.withWorkerPlan()` in `R/utils.R` (current lines 73–110, the full
roxygen block plus function body) with:

```r
#' Temporarily set a future parallel plan for the duration of an expression
#'
#' Also guards against requesting more OS threads than the machine has,
#' whenever more than one worker is involved: the *effective* number of
#' workers (from \code{workers}, or from the ambient \code{future} plan
#' when \code{workers = NULL}) times the *effective* number of rxode2
#' threads per worker (from \code{rxThreads}, or from
#' \code{rxode2::getRxThreads()} when \code{rxThreads = NULL}) must not
#' exceed the total core count, or the call aborts before anything is
#' evaluated or any global state is changed. A single worker (the default,
#' sequential case) is never subject to this check -- it cannot
#' oversubscribe by definition.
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
#'   best-effort broadcast into every worker of the active plan (whether
#'   newly created by this call or already ambient). \code{.plap()}'s own
#'   \code{rxThreads} argument remains the authoritative per-task mechanism
#'   for callers that use it; this broadcast exists so callers that do not
#'   still get an accurate thread count applied.
#' @return value of \code{expr}
#' @examples
#' .withWorkerPlan(NULL, 1 + 1)
#' @export
.withWorkerPlan <- function(workers, expr, rxThreads = NULL) {
  effectiveRxThreads <- resolveRxThreads(workers, rxThreads)
  effectiveWorkers <- .resolveEffectiveWorkers(workers)
  totalCores <- .resolveTotalCores()
  requested <- as.double(effectiveWorkers) * as.double(effectiveRxThreads)

  cli::cli_inform(c(
    "i" = "Workers                 : {effectiveWorkers}",
    "i" = "rxode2 threads / worker : {effectiveRxThreads}",
    "i" = "Total threads requested : {requested}",
    "i" = "Cores available         : {if (is.na(totalCores)) 'unknown' else totalCores}"
  ))

  # A single worker cannot oversubscribe -- rxode2's own thread count there
  # is already bounded by this machine's hardware, independent of this
  # feature. See the design's non-goals.
  if (
    effectiveWorkers > 1L &&
      !is.na(totalCores) &&
      requested > as.double(totalCores)
  ) {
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
    if (effectiveWorkers > 1L) {
      .broadcastRxThreads(effectiveRxThreads, effectiveWorkers)
    }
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
  if (workers > 1L) {
    .broadcastRxThreads(effectiveRxThreads, workers)
  }
  force(expr)
}

#' Broadcast an rxode2 thread-count setting to every worker in the current
#' future plan
#'
#' Best-effort: dispatches exactly \code{nWorkers} tasks under the current
#' plan, each setting \code{rxode2::setRxThreads(rxThreads)} in whichever
#' worker process it lands on. \code{future}'s default round-robin
#' scheduling makes each of \code{nWorkers} tasks land on a distinct worker
#' in the common case, so this closes the propagation gap for callers that
#' dispatch their own tasks without separately passing \code{rxThreads} to
#' \code{.plap()} -- it is not a hard guarantee for every possible
#' scheduling order (wrapped in \code{tryCatch()}, never blocks the run on
#' failure), so \code{.plap(rxThreads = ...)} remains the authoritative
#' per-task mechanism for callers that use it.
#' @param rxThreads thread count to set in each worker
#' @param nWorkers number of workers in the current plan
#' @return invisible NULL
#' @noRd
.broadcastRxThreads <- function(rxThreads, nWorkers) {
  if (!requireNamespace("future.apply", quietly = TRUE)) {
    return(invisible(NULL))
  }
  tryCatch(
    future.apply::future_lapply(
      seq_len(nWorkers),
      function(i) {
        rxode2::setRxThreads(rxThreads)
        NULL
      },
      future.seed = FALSE,
      future.packages = "rxode2"
    ),
    error = function(e) invisible(NULL)
  )
  invisible(NULL)
}
```

- [ ] **Step 5: Run tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); testthat::test_file('tests/testthat/test-utils.R')"`
Expected: PASS, all tests in the file green (including the pre-existing
ones from before this task and the Step 3b edits — this is the point where
a regression in the existing `.withWorkerPlan` tests would show up).

- [ ] **Step 6: Commit**

```bash
git add R/utils.R tests/testthat/test-utils.R
git commit -m "Add oversubscription guard, broadcast propagation, and rxThreads to .withWorkerPlan()"
```

---

### Task 5: Add `rxThreads` propagation to `.plap()` (with per-task restoration)

**Files:**
- Modify: `R/utils.R:1-44` (the current `.plap()` function)
- Test: `tests/testthat/test-utils.R`

**Corrected from the original plan:** the earlier draft set the thread
count on task entry but never restored it. Since `multisession` workers
are commonly reused across separate `.plap()` calls within one session, a
later call with `rxThreads = NULL` on a worker that previously ran a task
with `rxThreads = 4` would silently inherit that `4`. Each task now
captures its own worker's *current* thread count, sets the requested one,
runs `FUN`, and restores via `on.exit()`.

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

test_that(".plap: restores each worker's own prior thread count after a task", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()
  on.exit(rxode2::setRxThreads(threads_before), add = TRUE)
  future::plan("sequential")

  target <- if (threads_before == 1L) 2L else 1L
  .cur$.plap(1L, function(x) rxode2::getRxThreads(), rxThreads = target)

  # after the call, the main session's (== the sequential "worker"'s) own
  # setting must be back to what it was before the task ran
  expect_equal(rxode2::getRxThreads(), threads_before)
})

test_that(".plap: a later NULL call does not inherit an earlier call's rxThreads on a reused multisession pool", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  skip_if_not_installed("rxode2")
  plan_before <- future::plan()
  on.exit(future::plan(plan_before), add = TRUE)
  threads_before <- rxode2::getRxThreads()

  future::plan("multisession", workers = 1L)

  target <- if (threads_before == 1L) 2L else 1L
  .cur$.plap(1L, function(x) rxode2::getRxThreads(), rxThreads = target)

  # same (single, persistent) worker, second call, rxThreads = NULL: must
  # not still be reading back `target` from the first call.
  res <- .cur$.plap(1L, function(x) rxode2::getRxThreads(), rxThreads = NULL)

  expect_false(identical(unlist(res), target))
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
#'   captures its own worker's current \code{rxode2::getRxThreads()} value,
#'   sets \code{rxode2::setRxThreads(rxThreads)}, runs \code{FUN}, and
#'   restores the captured value on exit -- applied identically whether the
#'   call runs in the main process or inside a parallel worker, and safe
#'   for persistent \code{multisession} workers reused across separate
#'   \code{.plap()} calls (a later call does not inherit an earlier call's
#'   setting).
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
      origThreads <- rxode2::getRxThreads()
      on.exit(rxode2::setRxThreads(origThreads), add = TRUE)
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
git commit -m "Add rxThreads propagation to .plap() with per-task restoration"
```

---

### Task 6: Version bump and NEWS (with breaking-change note)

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
  than the machine has: whenever more than one worker is involved, it
  checks the effective worker count (from `workers`, or from the ambient
  `future` plan when `workers = NULL`) times the effective rxode2 thread
  count per worker (from the new `rxThreads` argument, or from
  `rxode2::getRxThreads()` when unspecified) against the total physical
  core count (`parallel::detectCores()`), and aborts with a clear message
  before evaluating anything if the product would exceed it. A single
  worker is never subject to this check.
* **Breaking change:** because rxode2's own default thread count was never
  designed with the assumption that multiple worker processes would each
  run a copy of it, existing calls to `.withWorkerPlan()` with `workers >
  1` or `workers = "auto"` that do not also set `rxThreads` will, on most
  real multi-core machines, now abort where they previously ran silently
  oversubscribed. Set `rxThreads` explicitly (e.g. `rxThreads = 1`) to
  restore the prior behavior.
* New `resolveRxThreads(workers, rxThreads)` resolves the effective rxode2
  thread count for a given `workers`/`rxThreads` combination, validating
  both arguments.
* `.plap()` gained an `rxThreads` argument that propagates the resolved
  thread count into every task (whether it runs in the main process or a
  `multisession` worker) and restores each worker's own prior setting
  afterward, so persistent workers reused across calls don't leak state
  between them. `.withWorkerPlan()` also best-effort broadcasts the
  resolved thread count to every worker in the active plan on its own, so
  callers that don't route `rxThreads` through their own `.plap()` calls
  still get an accurate thread count applied.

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

`rxThreads` is appended after `workers` in both signatures below — since
`workers` is already the *last* parameter in both `runBootstrap()`'s and
`modelBootstrap()`'s current signatures, this does not shift any existing
positional-call argument (unlike `nlmixr2scm`, where several parameters
follow `workers` today — see Task 11).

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
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-bootstrap.R')"`
from `C:\Users\justin\Documents\GitHub\nlmixr2boot`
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

- [ ] **Step 6: Resolve `rxThreads`, report the true effective worker count, and wire into `.withWorkerPlan()`/`.plap()`**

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

to (note: `worker_desc` now reports the *true* effective worker count via
`nlmixr2utils::.resolveEffectiveWorkers()` for the `workers = NULL` case,
rather than always printing the literal word "sequential" even when an
ambient parallel plan is active; the per-worker rxode2 thread count is
intentionally **not** duplicated here, since `.withWorkerPlan()`'s own
guard banner reports it a few lines later — see Step 6 continued below):

```r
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

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-bootstrap.R')"`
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
confirm the current line number of that section header before editing,
since a `grep -n` match makes this verified rather than assumed.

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
checks this before starting whenever more than one worker is involved:
effective `workers` times effective rxode2 threads per worker must not
exceed the total physical core count, or the call aborts with an
explanatory error before any fitting happens. (A single worker is never
subject to this check.)

```{r rxthreads-guard, error = TRUE}
parallel::detectCores() # total physical cores on this machine

# Deliberately request more threads than the machine has:
tryCatch(
  runBootstrap(
    fit,
    nboot = 2,
    restart = TRUE,
    workers = 2L,
    rxThreads = parallel::detectCores()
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
effective number of workers. **Note:** because rxode2's own default thread
count was never designed with multiple simultaneous workers in mind, an
existing `workers > 1` (or `workers = "auto"`) call that does not also set
`rxThreads` may now abort on most multi-core machines, where it previously
ran silently oversubscribed -- set `rxThreads` explicitly to restore the
prior behavior.

---

```

- [ ] **Step 3: Render the vignette to verify it builds**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); rmarkdown::render('vignettes/runBootstrap.Rmd', output_dir = tempdir(), quiet = TRUE)"`
Expected: completes without error; the rendered HTML shows the
`parallel::detectCores()` count, the caught-and-printed error from the
oversubscription attempt, and the successful `workers = 2L, rxThreads = 1L`
run.

- [ ] **Step 4: Commit**

```bash
git add vignettes/runBootstrap.Rmd
git commit -m "Document rxThreads in the runBootstrap vignette"
```

---

### Task 10: Version bump and NEWS (with breaking-change note)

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

**Positional compatibility, corrected from the original plan:**
`runSCM()`, `forwardSearch()`, `backwardSearch()`, and `.fitCandidatePairs()`
all have several existing parameters *after* `workers`/`context_pairs`
today (unlike `nlmixr2boot`'s two functions, where `workers` was already
last). `rxThreads` is **appended as the final parameter on each of these
four signatures** below, never inserted after `workers` — inserting it in
the middle would silently shift any existing positional-call argument
(e.g. `confirm`, `profileInit`, ...) onto the new parameter.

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

test_that("runSCM: rxThreads is appended as the last formal (positional compatibility)", {
  # Confirms rxThreads was appended, not inserted after workers -- an
  # existing positional caller passing arguments past `workers` (e.g.
  # `confirm`) must still bind to the same parameters as before.
  scm_formals <- names(formals(runSCM))
  expect_equal(scm_formals[length(scm_formals)], "rxThreads")
  expect_true(which(scm_formals == "workers") < which(scm_formals == "confirm"))
})

test_that("runSCM: prints the exact effective workers/rxThreads console numbers", {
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
      rxThreads = 3L
    )),
    "threads / worker.*3"
  )
})

test_that("runSCM: workers * rxThreads exceeding cores aborts (mocked core count)", {
  skip_if_not_installed("future")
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

  testthat::local_mocked_bindings(
    .resolveTotalCores = function() 4L,
    .package = "nlmixr2utils"
  )

  expect_error(
    suppressMessages(runSCM(
      fit,
      varsVec = c("ka"),
      covarsVec = c("WT"),
      confirm = FALSE,
      saveModels = FALSE,
      workers = 2L,
      rxThreads = 3L
    ))
  )
})
```

- [ ] **Step 3: Run the tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"`
from `C:\Users\justin\Documents\GitHub\nlmixr2scm`
Expected: FAIL — `rxThreads` not in `formals(runSCM)`, and
`unused argument (rxThreads = ...)` on the other two tests.

- [ ] **Step 4: Add `rxThreads` to `runSCM()`'s signature, appended last**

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

to (note `rxThreads` is added at the very end, **not** after `workers`):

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
  retryFailOnExhaustion = FALSE,
  rxThreads = NULL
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

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"`
Expected: PASS on all three new tests (the "workers * rxThreads exceeding
cores" test now aborts for the right reason, from `.withWorkerPlan()`'s
guard, using the mocked core count so it's independent of the real test
machine).

- [ ] **Step 7: Commit**

```bash
git add R/scm.R tests/testthat/test-scm.R
git commit -m "Add rxThreads to runSCM(), appended for positional compatibility"
```

---

### Task 12: Thread `rxThreads` through `forwardSearch()` and `backwardSearch()`

**Files:**
- Modify: `R/scm.R:2397-2417` (`forwardSearch()` signature)
- Modify: `R/scm.R:2687-2708` (`backwardSearch()` signature)
- Modify: `R/scm.R:480-522` (the `searchType == "scm"` branch's two calls, inside `runSCM()`)
- Modify: `R/scm.R:538-558` (the `searchType == "forward"` branch's call)
- Modify: `R/scm.R:573-592` (the `searchType == "backward"` branch's call)

Both signatures append `rxThreads` as their **last** formal parameter, for
the same positional-compatibility reason as Task 11. This task only
threads the parameter through function signatures and call sites — the two
`.fitCandidatePairs()` call sites *inside* `forwardSearch()`/
`backwardSearch()` are updated in Task 13, along with a test that actually
exercises thread propagation all the way down (this task alone has no
independently-testable behavior change, since `.fitCandidatePairs()`
doesn't accept `rxThreads` yet).

- [ ] **Step 1: Add `rxThreads` to `forwardSearch()`'s signature, appended last**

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

- [ ] **Step 2: Add `rxThreads` to `backwardSearch()`'s signature, appended last**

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
git commit -m "Thread rxThreads through forwardSearch()/backwardSearch(), appended last"
```

---

### Task 13: Thread `rxThreads` into `.fitCandidatePairs()` and its `.plap()` call, with separate forward/backward propagation tests

**Files:**
- Modify: `R/scm.R:1863-1883` (`.fitCandidatePairs()` signature)
- Modify: `R/scm.R:2306-2308` (the `.plap()` call's closing, to add `rxThreads`)
- Modify: `R/scm.R:2504-2524` (the call from `forwardSearch()`)
- Modify: `R/scm.R:2908-2925` (the call from `backwardSearch()`)
- Test: `tests/testthat/test-scm.R`

**Test design, corrected from the original plan:** the original plan's
single propagation test relied on `runSCM()`'s combined `"scm"` search
type with a mock returning an empty `list()`, wrapped in `try(silent =
TRUE)`. Two problems: (1) an empty/mocked forward result can legitimately
leave zero candidates for backward search to test (see
`.fitCandidatePairs()`'s existing `if (length(results) == 0) break`
handling), so the backward `.plap()` call may never execute at all — the
test would falsely appear to pass without ever proving backward
propagation; (2) `try(silent = TRUE)` would silently swallow a genuine
failure instead of failing the test loudly. This task uses **two separate
tests**, one with `searchType = "forward"` and one with `searchType =
"backward"` (via `includedRelations`, which gives backward search
candidates to test independently of any forward step), and does not
swallow errors.

- [ ] **Step 1: Write the failing tests**

Add to `tests/testthat/test-scm.R`:

```r

test_that("runSCM: rxThreads propagates to .fitCandidatePairs() via the forward path", {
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

  target <- 3L
  seen <- new.env()
  seen$threads <- NULL
  testthat::local_mocked_bindings(
    .plap = function(X, FUN, ..., rxThreads = NULL, .label = NULL) {
      seen$threads <- rxThreads
      list()
    },
    .package = "nlmixr2utils"
  )

  runSCM(
    fit,
    varsVec = c("ka"),
    covarsVec = c("WT"),
    confirm = FALSE,
    saveModels = FALSE,
    searchType = "forward",
    workers = 1L,
    rxThreads = target
  )

  expect_equal(seen$threads, target)
})

test_that("runSCM: rxThreads propagates to .fitCandidatePairs() via the backward path", {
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

  target <- 3L
  seen <- new.env()
  seen$threads <- NULL
  testthat::local_mocked_bindings(
    .plap = function(X, FUN, ..., rxThreads = NULL, .label = NULL) {
      seen$threads <- rxThreads
      list()
    },
    .package = "nlmixr2utils"
  )

  # searchType = "backward" with includedRelations gives backwardSearch()
  # candidates to test independently of any forward step, so its own
  # .fitCandidatePairs()/.plap() call is guaranteed to execute.
  runSCM(
    fit,
    includedRelations = list(list(var = "ka", covar = "WT")),
    confirm = FALSE,
    saveModels = FALSE,
    searchType = "backward",
    workers = 1L,
    rxThreads = target
  )

  expect_equal(seen$threads, target)
})
```

- [ ] **Step 2: Run the tests to verify they fail**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"`
from `C:\Users\justin\Documents\GitHub\nlmixr2scm`
Expected: FAIL — `seen$threads` is `NULL` on both tests (never set),
because `.fitCandidatePairs()` doesn't pass `rxThreads` to `.plap()` yet.
If the backward test instead fails with an error about `includedRelations`
or candidate construction before ever reaching `.fitCandidatePairs()`,
that's a signal the `includedRelations` shape used here doesn't match what
`buildPairs()`/`.enrichPairs()` expect for this fit — inspect those
functions' actual requirements (`grep -n "buildPairs <- function\|\.enrichPairs <- function" R/scm.R`) and adjust the `includedRelations` value
in both tests to a shape that reaches `.fitCandidatePairs()` cleanly,
rather than working around the underlying issue with `try()`.

- [ ] **Step 3: Add `rxThreads` to `.fitCandidatePairs()`'s signature, appended last**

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

- [ ] **Step 7: Run the tests to verify they pass**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); testthat::test_file('tests/testthat/test-scm.R')"`
Expected: PASS on both propagation tests. The call as written
(`local_mocked_bindings(.plap = ..., .package = "nlmixr2utils")`) is
testthat's documented pattern for mocking a function in a *different*
package's namespace than the one under test -- appropriate here since
`nlmixr2scm` calls `nlmixr2utils::.plap(...)`, not its own `.plap`. If it
errors, report the exact error message rather than silently switching to a
different testing strategy, since getting cross-namespace mocking subtly
wrong (e.g. mocking the wrong copy of the function) would make the test
pass without actually verifying propagation.

- [ ] **Step 8: Run the full nlmixr2scm test suite**

Run: `Rscript -e "devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = 'true'); devtools::test()"`
from `C:\Users\justin\Documents\GitHub\nlmixr2scm`
Expected: 0 failures across `test-scm.R` and `test-parsing.R` — this is
where a regression from threading a new parameter through
`forwardSearch()`/`backwardSearch()`/`.fitCandidatePairs()` (three
functions with long, easy-to-mistype argument lists) would surface.

- [ ] **Step 9: Commit**

```bash
git add R/scm.R tests/testthat/test-scm.R
git commit -m "Thread rxThreads through .fitCandidatePairs() and .plap(), test forward+backward separately"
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
```

(the `@param workers` block itself is unchanged — `rxThreads` gets its own
new block, added at the very end of the parameter list to match where it
was appended in the function signature; see Step 2)

- [ ] **Step 2: Add the new `@param rxThreads` block at the end of the parameter list**

Find the last `@param` entry in `runSCM()`'s roxygen block (currently
`retryFailOnExhaustion`, immediately before the `@return` tag) via:
`grep -n "@param retryFailOnExhaustion\|^#' @return" R/scm.R | head -5`

Insert a new `@param rxThreads` block immediately after the
`@param retryFailOnExhaustion` block and before `@return`, matching the
order `rxThreads` was appended in the function signature:

```r
#' @param rxThreads integer, \code{"auto"}, or \code{NULL}; number of rxode2
#'   OpenMP threads to use per worker while fitting candidate models.  When
#'   \code{NULL} (default), the current \code{rxode2::getRxThreads()} value
#'   is used and applied consistently to every worker.  \code{"auto"}
#'   divides the total core count evenly across the effective number of
#'   workers.  Whenever more than one worker is involved, \code{workers *
#'   rxThreads} must not exceed the machine's core count -- \code{runSCM()}
#'   aborts with an explanatory error before any fitting starts if it
#'   would, since each parallel worker is a separate process that runs its
#'   own independent rxode2 thread pool.  A single worker is never subject
#'   to this check.  Note this means an existing \code{workers > 1} or
#'   \code{workers = "auto"} call that does not also set \code{rxThreads}
#'   may now abort where it previously ran silently oversubscribed; set
#'   \code{rxThreads} explicitly (e.g. \code{rxThreads = 1}) to restore the
#'   prior behavior.
```

- [ ] **Step 3: Add a version floor to the `nlmixr2utils` dependency**

In `DESCRIPTION`, change line 36 from `    nlmixr2utils,` to
`    nlmixr2utils (>= 0.3),` (previously unpinned; the new
`resolveRxThreads()` export and the `rxThreads` parameters require it).

- [ ] **Step 4: Regenerate man pages**

Run: `Rscript -e "devtools::document(quiet = TRUE)"` from
`C:\Users\justin\Documents\GitHub\nlmixr2scm`

Check `git diff man/runSCM.Rd`: should show the new `\item{rxThreads}`
entry, positioned to match where it was added in the roxygen block (after
`retryFailOnExhaustion`). Revert any unrelated `DESCRIPTION`/`NAMESPACE`
formatting churn as in prior tasks — only the intentional `nlmixr2utils (>=
0.3)` line from Step 3 should be new in `DESCRIPTION`.

- [ ] **Step 5: Commit**

```bash
git add R/scm.R DESCRIPTION man/runSCM.Rd
git commit -m "Document rxThreads and pin nlmixr2utils dependency floor"
```

---

### Task 15: Version bump and NEWS (with breaking-change note)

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

* `runSCM()` gained an `rxThreads` argument (appended as the last
  parameter, to preserve positional-call compatibility) giving explicit,
  independent control over the number of rxode2 OpenMP threads used per
  parallel `workers` process. Whenever more than one worker is involved,
  `workers * rxThreads` is checked against the machine's physical core
  count before any candidate fitting starts, and the call aborts with an
  explanatory error if it would be exceeded -- each parallel worker runs
  its own independent rxode2 thread pool, so an unconstrained combination
  could otherwise request far more OS threads than the machine has. A
  single worker is never subject to this check. Requires `nlmixr2utils (>=
  0.3)`.
* **Breaking change:** an existing `runSCM(workers = N, ...)` call with `N
  > 1` (or `workers = "auto"`) that does not also set `rxThreads` may now
  abort on most multi-core machines, where it previously ran silently
  oversubscribed. Set `rxThreads` explicitly (e.g. `rxThreads = 1`) to
  restore the prior behavior.

```

- [ ] **Step 4: Commit**

```bash
git add DESCRIPTION NEWS.md
git commit -m "nlmixr2scm 0.4: rxThreads control and oversubscription guard"
```

---

## Final verification (all three repos)

- [ ] **Run the full test suite in each repo, in dependency order:**

```r
# From C:/Users/justin/Documents/GitHub/nlmixr2utils
devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = "true"); devtools::test()

# From C:/Users/justin/Documents/GitHub/nlmixr2boot
devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = "true"); devtools::test()

# From C:/Users/justin/Documents/GitHub/nlmixr2scm
devtools::load_all(quiet = TRUE); Sys.setenv(NOT_CRAN = "true"); devtools::test()
```

Expected: 0 failures in all three.

- [ ] **Run `devtools::check()` on all three repos** (review's Required
  Change 7 — `devtools::test()` alone does not catch `R CMD check`-level
  issues like documentation/NAMESPACE mismatches):

```r
# From each of the three repo directories in turn:
devtools::check(quiet = FALSE)
```

Expected: no new `WARNING`/`ERROR` introduced relative to each repo's
pre-existing baseline (some pre-existing `NOTE`s in these packages may be
unrelated to this change — only investigate ones that reference
`rxThreads`, `resolveRxThreads`, `.withWorkerPlan`, `.plap`,
`.resolveEffectiveWorkers`, or `.broadcastRxThreads`).

- [ ] **Manually confirm the fix to Blocking Issue 1 against a real,
  policy-constrained environment** (not the mocked unit tests — this is
  the actual reproduction the review used):

```r
# From C:/Users/justin/Documents/GitHub/nlmixr2boot
devtools::load_all(quiet = TRUE)
Sys.setenv("_R_CHECK_LIMIT_CORES_" = "true")
cat("future::availableCores():", future::availableCores(), "\n")   # should be small/shrunk
cat("parallel::detectCores():", parallel::detectCores(), "\n")     # should be the real count
cat("rxode2::getRxThreads():", rxode2::getRxThreads(), "\n")
# A plain sequential call (the default) must NOT abort here, even though
# future::availableCores() is artificially shrunk:
nlmixr2utils::.withWorkerPlan(NULL, rxThreads = NULL, 1 + 1)
```

Expected: the `.withWorkerPlan()` call prints its informational line and
returns `2` without error, confirming the sequential/default path is
immune to the policy-shrunk `availableCores()` value.

- [ ] **Confirm no unrelated files were changed:**

```bash
cd C:/Users/justin/Documents/GitHub/nlmixr2utils && git status --short
cd C:/Users/justin/Documents/GitHub/nlmixr2boot && git status --short
cd C:/Users/justin/Documents/GitHub/nlmixr2scm && git status --short
```

Expected: clean working tree in all three (everything committed in Tasks
1–15), no stray tooling-churn files left uncommitted or unreverted.

- [ ] **Report the `nlmixr2sir`/`nlmixr2llp`/`nlmixr2sse` follow-up to the
  user.** These three packages call `.withWorkerPlan()` today and now
  inherit the guard and best-effort broadcast propagation automatically
  (Task 4), but were not modified or tested in this round, and their users
  have no way to set `rxThreads` explicitly yet. Do not silently expand
  this plan to include them — flag it as a candidate follow-up instead.
