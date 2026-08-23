# Critical Review: Worker/rxode2-Thread Oversubscription Guard Plan

## Summary

The plan is not implementation-ready. Its central guard conflicts with the
stated sequential behavior, propagation is incomplete across existing
consumers, and several tests can pass falsely or fail depending on machine
core count.

## Critical Issues (Blocking)

### 1. The guard breaks existing/default sequential behavior

The proposed implementation always checks
`effectiveWorkers * effectiveRxThreads` ([plan:609](2026-08-23-worker-rxthread-guard-plan.md#L609)).
This contradicts the design's non-goal that sequential runs should remain
unchanged
([spec:56](../specs/2026-08-23-worker-rxthread-guard-design.md#L56)).

This is reproducible locally:

- In a normal session, 32 available cores, 16 rxode2 threads, and
  `workers = "auto"` resolve to 31 workers, requesting 496 threads and
  aborting.
- With `_R_CHECK_LIMIT_CORES_=true`, `availableCores()` reports 2 while
  rxode2 still reports 16 threads, so even default `workers = NULL` aborts.

Consequently, the existing `"auto"` tests that the plan says should remain
green will fail. The plan incorrectly claims only one existing test needs
updating ([plan:542](2026-08-23-worker-rxthread-guard-plan.md#L542)).

Decide explicitly whether the guard applies when `effectiveWorkers == 1`. If
the non-goal stands, skip the oversubscription abort for sequential execution.
If not, revise the design, defaults, documentation, and all existing tests.

### 2. The shared guard does not guarantee the thread count it checks

`.withWorkerPlan()` calculates a thread count but admits it cannot propagate
it into workers
([plan:596](2026-08-23-worker-rxthread-guard-plan.md#L596)). Propagation only
occurs when every caller separately forwards the value into `.plap()`.

Existing reverse dependencies do not do that:

- `nlmixr2sir/R/sir.R:394`
- `nlmixr2sse/R/run-sse.R:412`
- `nlmixr2llp/R/profile.R:1190`, which bypasses `.plap()` and calls
  `future_lapply()` directly

Those packages will receive the new guard, but their workers may use a
different thread count from the value checked. That is a false safety
guarantee. Either update every reverse-dependent call chain or redesign the
helper so the resolved value is automatically available to worker execution.

### 3. `.plap()` leaks thread state across calls and persistent workers

The wrapper sets the rxode2 thread count but never restores it
([plan:765](2026-08-23-worker-rxthread-guard-plan.md#L765)). A later
`.plap(rxThreads = NULL)` deliberately leaves the function unwrapped
([plan:726](2026-08-23-worker-rxthread-guard-plan.md#L726)), so reused workers
inherit the previous call's setting.

Capture `getRxThreads()` inside each task and restore it with `on.exit()`. Add
a test that reuses the same multisession pool across a non-`NULL` call followed
by a `NULL` call.

## Required Changes

### 1. Make the oversubscription tests portable

`totalCores * totalCores` does not exceed the limit when `totalCores == 1`;
this affects the utility, bootstrap, SCM, and vignette examples
([plan:997](2026-08-23-worker-rxthread-guard-plan.md#L997),
[plan:1453](2026-08-23-worker-rxthread-guard-plan.md#L1453)). Use
`workers = 1L, rxThreads = totalCores + 1L`, or mock the core resolver for
unit tests. Do not create an ambient multisession plan with
`workers = totalCores`; that can launch dozens of processes.

### 2. Test both SCM propagation paths

The mock returns `list()`, then `try(..., silent = TRUE)` swallows the
resulting failure
([plan:2246](2026-08-23-worker-rxthread-guard-plan.md#L2246)). Execution stops
after the first forward call, so backward propagation is never proven. Add
separate forward and backward tests and do not swallow arbitrary errors.

### 3. Preserve positional compatibility in `runSCM()`

The plan inserts `rxThreads` between `workers` and `confirm`
([plan:1774](2026-08-23-worker-rxthread-guard-plan.md#L1774)). This breaks
existing positional callers. Append it to the public signature instead.

### 4. Validate `workers` in `resolveRxThreads()`

The resolver only validates `rxThreads`
([plan:370](2026-08-23-worker-rxthread-guard-plan.md#L370)). Invalid `workers`
combined with `"auto"` can produce coercion warnings, `NA`, or unrelated
errors before `.withWorkerPlan()` emits the intended validation error. Call
`.validateWorkers()` first.

### 5. Handle integer overflow

Two valid large integers can make
`effectiveWorkers * effectiveRxThreads` become `NA_integer_`, after which the
guard condition fails with `missing value where TRUE/FALSE needed`. Calculate
the product as double and reject inputs exceeding `.Machine$integer.max` where
integer conversion is required.

### 6. Correct the Windows commands

Commands such as `NOT_CRAN=true Rscript ...`
([plan:1048](2026-08-23-worker-rxthread-guard-plan.md#L1048)) are POSIX syntax,
while this plan explicitly targets Windows/PowerShell. Use
`$env:NOT_CRAN='true'; Rscript ...` or rely solely on `Sys.setenv()`.

### 7. Expand verification

Final verification covers only three repositories
([plan:2604](2026-08-23-worker-rxthread-guard-plan.md#L2604)) and runs
`devtools::test()`, not package checks. Add `R CMD check` or
`devtools::check()` under constrained-core conditions and test all reverse
dependencies using these exported helpers.

## Suggestions

- The bootstrap banner says `workers = NULL` is "sequential" even when
  inheriting a parallel ambient plan
  ([plan:1255](2026-08-23-worker-rxthread-guard-plan.md#L1255)). Report the
  resolved worker count instead.
- Avoid duplicate worker/thread reporting from both `modelBootstrap()` and
  `.withWorkerPlan()`.
- Assert exact reported worker/thread/core values; matching only `"Workers"`
  cannot catch incorrect or contradictory output.
- Remove or replace the plan's required `superpowers:*` implementation skill
  unless that dependency is guaranteed to exist.

## Verdict

**Request Changes.** The most likely incident is either default jobs
unexpectedly aborting in constrained environments or the guard approving a
configuration that still oversubscribes in an unmodified consumer.

## Recommended Next Step

Revise the design decision for sequential execution first, then redesign
propagation/restoration and replace the nondeterministic tests. After that,
the task breakdown can remain largely intact.
