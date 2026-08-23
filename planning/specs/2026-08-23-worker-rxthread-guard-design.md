# Worker/rxode2-thread oversubscription guard — design

Date: 2026-08-23
Status: Approved for planning

## Problem

`runBootstrap()` (`nlmixr2boot`) and `runSCM()` (`nlmixr2scm`) both have a
`workers` argument that parallelizes model refits across separate R
processes via `future::multisession` (through the shared
`nlmixr2utils::.withWorkerPlan()` / `.plap()` helpers). Independently,
`rxode2` uses its own OpenMP thread pool to solve the ODE system inside each
model fit, controlled globally per-process via `rxode2::setRxThreads()` /
`rxode2::getRxThreads()` (default at package load: 50% of that process's
logical cores).

These two axes of parallelism are currently uncoordinated:

- Each `future::multisession` worker is a fresh R process that independently
  initializes its own rxode2 thread pool to rxode2's own default — it does
  not inherit the main session's `setRxThreads()` state.
- `workers = N` has no visibility into, or control over, how many rxode2
  threads each of those N worker processes will use.

The result: `workers = N` combined with an unconstrained rxode2 thread count
per worker can request `N * rxThreadsPerWorker` OS threads, which can
substantially exceed the machine's actual core count — oversubscription that
degrades performance unpredictably rather than failing clearly.

The risk is not limited to an explicit `workers = N` argument: a user who
has already configured their own parallel `future::plan()` before calling
`runBootstrap(workers = NULL)` / `runSCM(workers = NULL)` (the default,
which inherits the ambient plan) faces the identical risk.

## Goals

1. Detect when the *effective* combination of parallel workers and rxode2
   threads per worker would request more OS threads than the machine has,
   and stop with a clear, actionable error before any fitting starts.
2. Detection must account for an ambient `future::plan()` set by the user
   before calling `runBootstrap()`/`runSCM()`, not just an explicit
   `workers=` argument.
3. Give the user explicit, independent control over both axes: how many
   parallel workers, and how many rxode2 threads each worker uses.
4. Always surface the resolved worker count and rxode2-thread-per-worker
   count as console output when a bootstrap or SCM run starts, regardless of
   whether the guard fires.
5. Never leave global process state (the `future::plan()`, the main
   session's rxode2 thread count) mutated after the call returns.

## Non-goals

- No automatic adjustment of `rxThreads` to fit under the core limit when
  the user hasn't specified one — the guard hard-stops instead (explicit
  control over auto-magic, confirmed with the user).
- No change to how rxode2 threads are chosen *within* a single sequential
  (non-parallel-worker) `runBootstrap()`/`runSCM()` call beyond making that
  count visible/overridable — sequential runs already only ever use one
  process's worth of rxode2 threads, so there's no oversubscription risk to
  guard against there, only the desire to give the user explicit control.

## Scope / location

This is implemented in the shared `nlmixr2utils` helpers so
`nlmixr2boot`, `nlmixr2sir`, `nlmixr2llp`, and `nlmixr2scm` — all of which
use `.withWorkerPlan()` / `.plap()` for the same worker-parallel pattern —
get the same protection automatically at the guard/propagation level.

Two consumer packages are in scope for today's change, exposing the new
`rxThreads` argument on their own public API and threading it through:

- `nlmixr2boot::runBootstrap()` (and its internal `modelBootstrap()`).
- `nlmixr2scm::runSCM()`.

`nlmixr2sir` and `nlmixr2llp` are not touched in this round — they inherit
the underlying guard/propagation behavior for free the next time someone
adds a `rxThreads` argument to their own `workers`-taking entry points, but
that's out of scope here since neither was named as a target.

## API changes

### `nlmixr2utils::.withWorkerPlan(workers, expr, rxThreads = NULL)`

New `rxThreads` parameter, same shape of values as the existing `workers`
parameter:

- `NULL` (default): don't request a specific rxode2 thread count. The
  *current* `rxode2::getRxThreads()` value (in the calling/main session,
  captured before any plan change) is used as `effectiveRxThreads` for both
  the oversubscription check and for propagation into workers — i.e. workers
  are made to match whatever the main session is currently configured to
  use, rather than each independently falling back to rxode2's own
  50%-of-that-process's-cores default.
- A positive integer: explicit rxode2 threads per worker.
- `"auto"`: `max(1L, floor(totalCores / effectiveWorkers))`.

Behavior, in order:

1. Validate `rxThreads` (new `.validateRxThreads()` helper, mirroring the
   existing `.validateWorkers()`).
2. Resolve `effectiveWorkers`:
   - `workers` explicit and numeric → `as.integer(workers)`.
   - `workers = "auto"` → `max(1L, future::availableCores(omit = 1L))`
     (existing behavior, unchanged).
   - `workers = NULL` → `future::nbrOfWorkers()` if `future` is installed
     (reflects the ambient plan; `1L` for a `sequential` plan), else `1L`.
3. Resolve `effectiveRxThreads`:
   - `rxThreads` explicit numeric → `as.integer(rxThreads)`.
   - `rxThreads = "auto"` → `max(1L, floor(totalCores / effectiveWorkers))`.
   - `rxThreads = NULL` → `rxode2::getRxThreads()`.
4. `totalCores <- future::availableCores()` (if `future` unavailable, fall
   back to `parallel::detectCores()`; if that's also `NA`, skip the
   guard entirely and just report the numbers — never block on an unknown
   core count).
5. `cli::cli_inform()` a line reporting `effectiveWorkers`,
   `effectiveRxThreads`, the product, and `totalCores` — unconditionally,
   every call.
6. If `effectiveWorkers * effectiveRxThreads > totalCores`:
   `cli::cli_abort()` with the same four numbers and a concrete fix,
   e.g. *"Requested 8 workers x 8 rxode2 threads = 64 threads, but only 8
   cores are available. Lower `workers` or set `rxThreads` (e.g.
   `rxThreads = 1`) so their product is <= 8."* Nothing further executes —
   `expr` is not evaluated.
7. Capture `origThreads <- rxode2::getRxThreads()` and
   `on.exit(rxode2::setRxThreads(origThreads), add = TRUE)`, mirroring the
   existing `on.exit(future::plan(oplan), add = TRUE)` restoration of the
   prior plan. This restores the *main session's* rxode2 thread setting
   after the call returns; it does not need to do anything for worker
   processes (see `.plap()` below).
8. Existing plan-setting logic (`future::plan("sequential")` /
   `future::plan("multisession", workers = effectiveWorkers)`) proceeds
   unchanged based on `effectiveWorkers`.
9. `force(expr)`.

The existing early-return (`if (is.null(workers)) return(force(expr))`)
is removed — even a `NULL`/unspecified `workers` argument must go through
the guard, because the ambient-plan case needs to be checked.

### `nlmixr2utils::.plap(X, FUN, ..., rxThreads = NULL, .label = NULL)`

New `rxThreads` parameter. When non-`NULL`, `.plap()` wraps `FUN` so every
task invocation starts with `rxode2::setRxThreads(rxThreads)` *before*
calling the original `FUN` — applied identically whether the task executes
in the main process (`lapply`/sequential `future_lapply`) or inside a
`multisession` worker. This is the single code path that makes the resolved
thread count actually take effect, since each `multisession` worker is a
separate process that does not inherit the main session's rxode2 state.
Because this re-asserts the desired value on every call, persistent
`multisession` workers (which `future` may reuse across calls within a
session) never need separate restoration — the next call that cares will
just set it again.

`.withWorkerPlan()` does not call `.plap()` itself (callers structure their
own `expr` to call `.plap()`, as `modelBootstrap()` already does today) — it
is `.withWorkerPlan()`'s caller's responsibility to pass the *same*
`effectiveRxThreads` value it resolved through to its own `.plap()` call.

Rather than smuggling the resolved value out of `.withWorkerPlan()`'s return
value, `nlmixr2boot::modelBootstrap()` (and any other caller) resolves
`rxThreads` itself once, before calling `.withWorkerPlan()`, using
a new small exported helper `nlmixr2utils::resolveRxThreads(workers, rxThreads)`
that contains exactly the resolution logic in steps 2–4 above (shared by
both `.withWorkerPlan()` and callers, so there is one implementation, not
two). `.withWorkerPlan()` calls this helper internally for its own guard
check; callers call it once up front to get the concrete integer they then
pass to both `.withWorkerPlan(rxThreads = ...)` (for the guard + restore)
and `.plap(rxThreads = ...)` (for worker propagation) — both receiving the
same already-resolved integer, so there's no ambiguity or double-resolution
drift between "auto" being computed twice differently.

### `nlmixr2boot::runBootstrap()` / `modelBootstrap()`

New `rxThreads = NULL` parameter on both (same position/family as
`workers`), documented identically to `.withWorkerPlan()`'s `rxThreads`.
Passed straight through to `nlmixr2utils::resolveRxThreads()` and on to
`.withWorkerPlan()` / `.plap()`.

### `nlmixr2scm::runSCM()`

Same addition, same semantics: new `rxThreads = NULL` parameter, documented
identically (mirrors `runSCM()`'s existing `@param workers` doc block).
`nlmixr2scm`'s structure differs from `nlmixr2boot`'s in *where* the two
`nlmixr2utils` calls happen — `runSCM()` itself calls
`nlmixr2utils::.withWorkerPlan(workers, { ... })` directly (wrapping calls to
`forwardSearch()` / `backwardSearch()`), while the matching
`nlmixr2utils::.plap()` call lives several levels deeper, inside the
internal `@noRd` helper `.fitCandidatePairs()` (called from
`forwardSearch()`/`backwardSearch()`), not in `runSCM()` itself. Both call
sites need the same already-resolved `effectiveRxThreads` value, so
`rxThreads` must be threaded as a parameter through `forwardSearch()` and
`backwardSearch()` down to `.fitCandidatePairs()`, the same way `workers`
already is *not* threaded that way today (today, `workers` is only consumed
once, at the top, by `.withWorkerPlan()` — `.fitCandidatePairs()`'s
`.plap()` call currently passes no `rxThreads`/thread-related argument at
all). This is a wider diff in `nlmixr2scm` than in `nlmixr2boot`, but the
same resolve-once-pass-twice pattern.

## Data flow

```
runBootstrap(workers=, rxThreads=)
  -> modelBootstrap(workers=, rxThreads=)
       effectiveWorkers  <- resolve via .withWorkerPlan's own logic (unchanged path)
       effectiveRxThreads <- nlmixr2utils::resolveRxThreads(workers, rxThreads)
       nlmixr2utils::.withWorkerPlan(workers, rxThreads = effectiveRxThreads, {
         nlmixr2utils::.plap(
           pending_indices, FUN, rxThreads = effectiveRxThreads, .label = ...
         )
       })
```

```
runSCM(workers=, rxThreads=)
  effectiveRxThreads <- nlmixr2utils::resolveRxThreads(workers, rxThreads)
  nlmixr2utils::.withWorkerPlan(workers, rxThreads = effectiveRxThreads, {
    forwardSearch(..., rxThreads = effectiveRxThreads)
      -> .fitCandidatePairs(..., rxThreads = effectiveRxThreads)
           -> nlmixr2utils::.plap(seq_len(nrow(pairs)), FUN, rxThreads = effectiveRxThreads)
    backwardSearch(..., rxThreads = effectiveRxThreads)   # same pattern
      -> .fitCandidatePairs(..., rxThreads = effectiveRxThreads)
  })
```

`.withWorkerPlan()` re-derives `effectiveWorkers`/`effectiveRxThreads`
itself internally (via the same shared `resolveRxThreads()` plus its
existing workers-resolution logic) for the guard check and console message
— this is intentionally redundant with the caller's own resolution (both
call the same pure function with the same inputs, so they agree) rather
than trying to pass resolved values through the `workers`/`rxThreads`
arguments themselves, keeping `.withWorkerPlan()` usable standalone.

## Error handling

- Guard fires → `cli::cli_abort()`, `expr` never evaluated, no plan change,
  no thread-count mutation (the abort happens before the
  `on.exit`/plan-switch, so there's nothing to restore).
- `future` not installed → existing behavior (warn, ignore `workers`, run
  sequentially) is preserved; `rxThreads` is still validated and applied via
  `rxode2::setRxThreads()` directly (no need for `future` to control rxode2
  threading in a plain sequential run) with its own `on.exit` restore.
- `future::availableCores()` / `parallel::detectCores()` both return `NA`
  (can happen in some sandboxed/CI environments) → skip the numeric
  comparison, still print the informational line noting the core count is
  unknown.
- Invalid `rxThreads` (not `NULL`/`"auto"`/a positive whole number) →
  `cli::cli_abort()` immediately via `.validateRxThreads()`, mirroring
  `.validateWorkers()`'s existing behavior for `workers`.

## Testing plan

`nlmixr2utils` (new/updated tests in its own test suite):

- `resolveRxThreads()`: `NULL` returns current `getRxThreads()`; explicit
  integer passes through; `"auto"` divides `totalCores` by
  `effectiveWorkers` correctly (including rounding down and the
  minimum-1 floor).
- `.withWorkerPlan()`: guard fires (`cli_abort`) when
  `effectiveWorkers * effectiveRxThreads > totalCores`; does not fire when
  equal to or under; fires correctly when `workers = NULL` but an ambient
  parallel plan is already active (set up test with
  `withr::local_options()`/`future::plan()` inside the test, restored after);
  restores `rxode2::getRxThreads()` after the call via `on.exit`, including
  when `expr` throws.
- `.plap()`: `rxThreads` propagates — set up a `FUN` that returns
  `rxode2::getRxThreads()` and confirm the returned value matches what was
  requested, both under `sequential` and `multisession` plans.

`nlmixr2boot` (new/updated tests in `tests/testthat/test-bootstrap.R`):

- `runBootstrap(workers = 8, rxThreads = 8, ...)` on a fixture where
  `8 * 8` exceeds the test machine's core count throws with the guard
  message (use `future::availableCores()` in the test itself to compute a
  combination guaranteed to exceed it, so the test is portable across CI
  machines rather than hardcoding a specific core count).
- `runBootstrap(workers = 1L, rxThreads = 1L, ...)` still runs successfully
  (regression check that the new parameter doesn't break the existing
  sequential path already covered by prior tests).
- Console output includes the effective workers/threads line (via
  `testthat::expect_message()` / `local_reproducible_output()` capture,
  matching the existing style already used in this suite for `cli`-based
  output where relevant).

`nlmixr2scm` (new/updated tests in `tests/testthat/test-scm.R`):

- Same guard-fires / guard-does-not-fire / console-output checks as
  `nlmixr2boot`'s, applied to `runSCM(workers=, rxThreads=)` instead of
  `runBootstrap()`.
- `rxThreads` propagation reaches `.fitCandidatePairs()`'s `.plap()` call for
  *both* the forward and backward search paths (`searchType = "forward"` and
  `"backward"`), since `rxThreads` has to be threaded through two separate
  call chains (`forwardSearch()` and `backwardSearch()`), not one — this is
  the case most likely to be missed if the parameter is added to
  `forwardSearch()` but the mirrored change to `backwardSearch()` is
  forgotten.
- `runSCM(workers = 1L, rxThreads = 1L, ...)` still runs successfully
  (regression check against the existing sequential path).

## Documentation updates

- `nlmixr2boot::runBootstrap()` roxygen: new `@param rxThreads` matching
  `@param workers`'s existing documentation style; update the `@examples`
  block if it demonstrates `workers`.
- `nlmixr2boot` `NEWS.md` / `DESCRIPTION` version bump (next patch/minor
  version after 0.3).
- `nlmixr2utils` `NEWS.md` / `DESCRIPTION` version bump; `nlmixr2boot`'s
  `nlmixr2utils (>= 0.2)` version constraint in `DESCRIPTION` needs bumping
  to the new `nlmixr2utils` version once released, since `resolveRxThreads()`
  and the new `.withWorkerPlan()`/`.plap()` parameters are new exports.
- `vignettes/runBootstrap.Rmd`: add a short subsection (near the existing
  "Parallel execution" section) demonstrating `rxThreads`, the guard error,
  and the console reporting line.
- README.md: not expected to need changes (it doesn't currently document
  `workers` in detail either) — confirm during implementation and update
  only if the "Basic Use" section's parallel-relevant claims become stale.
- `nlmixr2scm::runSCM()` roxygen: new `@param rxThreads` matching
  `@param workers`'s existing documentation style (see
  `R/scm.R` lines 123–127 for the `workers` doc block to mirror).
- `nlmixr2scm` `NEWS.md` / `DESCRIPTION` version bump (next version after
  the current 0.3). Unlike `nlmixr2boot`, `nlmixr2scm`'s `DESCRIPTION`
  currently depends on plain `nlmixr2utils` with no version floor at all —
  add `nlmixr2utils (>= <new version>)` at the same time, both because the
  new exports require it and for consistency with `nlmixr2boot`'s existing
  practice of pinning a floor.

## Open risk / dependency note

This plan assumes `nlmixr2utils`'s repository at
`C:\Users\justin\Documents\GitHub\nlmixr2utils` is the one actually released
to whatever registry `nlmixr2boot` and `nlmixr2scm` install from (per
`DESCRIPTION`, `nlmixr2boot` currently depends on `nlmixr2utils (>= 0.2)`,
`nlmixr2scm` depends on unpinned `nlmixr2utils`, and all three are
presumably installed from local/GitHub sources in this development
environment, not CRAN). Implementation must confirm the local
`nlmixr2utils` checkout is what `nlmixr2boot`'s and `nlmixr2scm`'s tests
actually load (`devtools::load_all()` on either package alone will use
whatever `nlmixr2utils` is installed in the library, not necessarily this
local checkout) before relying on the new exports being visible.
