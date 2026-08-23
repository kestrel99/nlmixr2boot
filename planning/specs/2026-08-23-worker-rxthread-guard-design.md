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

**Correction from review (2026-08-23):** the first draft of this design
checked the guard unconditionally, and used `future::availableCores()` as
the "total cores" ceiling. Both were bugs, confirmed by reproduction:

- `future::availableCores()` is *policy-adjustable* — it respects
  `_R_CHECK_LIMIT_CORES_` (a CRAN-compliance env var), `options(mc.cores=)`,
  and HPC scheduler allocations, and can report far fewer cores than the
  machine actually has (reproduced: 32 real cores, `availableCores()` drops
  to 2 under `_R_CHECK_LIMIT_CORES_=true`). `rxode2` does not respect that
  same env var, so checking `effectiveWorkers * effectiveRxThreads` against
  a policy-shrunk `availableCores()` produces false-positive aborts —
  including in the single-sequential-worker case the non-goals explicitly
  say must be unaffected. `parallel::detectCores()` (the true physical/
  logical core count) is the correct ceiling for *this* check; a separate,
  policy-aware `future::availableCores(omit = 1L)` remains correct for
  deciding how many workers `"auto"` should actually spawn — those are two
  different questions and must not share one source.
- The guard must not evaluate at all when `effectiveWorkers <= 1`: a single
  process (whether truly sequential, or `workers = 1` explicitly) cannot
  oversubscribe by definition — rxode2's own thread count there is bounded
  by the same machine's hardware regardless of this feature, exactly as the
  non-goals state. Skipping the check there, rather than relying on the
  `detectCores()` fix alone to usually pass, removes the failure mode
  entirely rather than shrinking it.

Behavior, in order:

1. Validate `workers` (`.validateWorkers()`) and `rxThreads`
   (new `.validateRxThreads()` helper, mirroring `.validateWorkers()`) —
   both now happen inside `resolveRxThreads()` (see below), so `workers`
   is validated before `.resolveEffectiveWorkers()` ever coerces it.
2. Resolve `effectiveWorkers` (`.resolveEffectiveWorkers()`, `@noRd`):
   - `workers` explicit and numeric → `as.integer(workers)`.
   - `workers = "auto"` → `max(1L, future::availableCores(omit = 1L))` if
     `future` is installed, else `1L` (existing behavior, unchanged —
     `"auto"` legitimately wants the policy-aware worker count).
   - `workers = NULL` → `future::nbrOfWorkers()` if `future` is installed
     (reflects the ambient plan; `1L` for a `sequential` plan), else `1L`.
3. Resolve `effectiveRxThreads` (`resolveRxThreads()`, exported):
   - `rxThreads` explicit numeric → `as.integer(rxThreads)`.
   - `rxThreads = "auto"` → `max(1L, floor(totalCores / effectiveWorkers))`,
     using the `detectCores()`-based `totalCores` from step 4.
   - `rxThreads = NULL` → `rxode2::getRxThreads()`.
4. `totalCores` (`.resolveTotalCores()`, `@noRd`) `<- parallel::detectCores()`
   (falling back to `future::availableCores()` only if `detectCores()`
   itself returns `NA`, which happens on some restricted platforms; if
   *both* are `NA`, skip the numeric comparison in step 6 entirely and just
   report "unknown" — never block on an unknown core count).
5. `cli::cli_inform()` a line reporting `effectiveWorkers`,
   `effectiveRxThreads`, the product (computed as `double`, see Required
   Change 5 below), and `totalCores` — unconditionally, every call,
   regardless of whether step 6 will fire.
6. **Only when `effectiveWorkers > 1`**: if
   `as.double(effectiveWorkers) * as.double(effectiveRxThreads) >
   as.double(totalCores)` (skipped entirely if `totalCores` is `NA`):
   `cli::cli_abort()` with the same four numbers and a concrete fix,
   e.g. *"Requested 8 workers x 8 rxode2 threads = 64 threads, but only 8
   cores are available. Lower `workers` or set `rxThreads` (e.g.
   `rxThreads = 1`) so their product is <= 8."* Nothing further executes —
   `expr` is not evaluated, no plan or thread-count mutation has happened
   yet.
7. Capture `origThreads <- rxode2::getRxThreads()` and
   `on.exit(rxode2::setRxThreads(origThreads), add = TRUE)`, mirroring the
   existing `on.exit(future::plan(oplan), add = TRUE)` restoration of the
   prior plan. This restores the *main session's* rxode2 thread setting
   after the call returns.
8. Existing plan-setting logic (`future::plan("sequential")` /
   `future::plan("multisession", workers = effectiveWorkers)`) proceeds
   unchanged based on `effectiveWorkers`.
9. `rxode2::setRxThreads(effectiveRxThreads)` in the main session, then —
   **only when `effectiveWorkers > 1`** — a best-effort broadcast (new
   `.broadcastRxThreads()` helper, `@noRd`) that dispatches exactly
   `effectiveWorkers` no-op tasks under the now-current plan, each setting
   `rxode2::setRxThreads(effectiveRxThreads)` in whichever worker it lands
   on. `future`'s default round-robin scheduling makes each of
   `effectiveWorkers` tasks land on a distinct worker in the common case,
   so this applies the resolved thread count to *every* worker in the
   plan — whether that plan was just created by this call (`workers`
   explicit) or was already active (`workers = NULL`, ambient plan) —
   without requiring the caller to separately route `rxThreads` through its
   own `.plap()`/`future_lapply()` calls. This is what closes the
   propagation gap for `.withWorkerPlan()` callers that are not updated to
   accept their own `rxThreads` argument (see "Reverse-dependency
   propagation" below) — it is best-effort (wrapped in `tryCatch()`,
   never blocks the run), not a hard guarantee for every possible
   scheduling edge case, so callers that *do* route `rxThreads` through
   `.plap()` (§ below) still should, as the authoritative per-task
   mechanism.
10. `force(expr)`.

The existing early-return (`if (is.null(workers)) return(force(expr))`)
is removed — even a `NULL`/unspecified `workers` argument must go through
steps 1–9, because the ambient-plan case needs to be checked and the
resolved thread count still needs to be applied/broadcast.

### Reverse-dependency propagation (`nlmixr2sir`, `nlmixr2llp`, `nlmixr2sse`)

These packages call `nlmixr2utils::.withWorkerPlan(workers, expr)` today
without any `rxThreads` argument of their own (confirmed:
`nlmixr2sir/R/sir.R:394`, `nlmixr2sse/R/run-sse.R:412`,
`nlmixr2llp/R/profile.R:1190` — the last of which bypasses `.plap()`
entirely and calls `future_lapply()` directly). None of the three are in
scope for today's round (only `nlmixr2boot` and `nlmixr2scm` were
requested) — but thanks to the step-9 broadcast above, all three now get
the oversubscription guard *and* reasonably-accurate thread propagation
into their existing worker pools automatically, with no code changes on
their part, because `.withWorkerPlan()` itself pushes the resolved thread
count into every worker in the plan it manages, not just into tasks that
explicitly ask for it. The one gap that remains for these three: because
they don't accept a `rxThreads` argument of their own, their users have no
way to *set* `rxThreads` explicitly for their runs (only the `NULL`/
ambient-`getRxThreads()` default and the guard apply) — closing that
gap for a given package requires adding a `rxThreads` argument to it the
same way this design adds one to `runBootstrap()`/`runSCM()`, which is
follow-up work, not part of this round.

### `nlmixr2utils::.plap(X, FUN, ..., rxThreads = NULL, .label = NULL)`

New `rxThreads` parameter. When non-`NULL`, `.plap()` wraps `FUN` so every
task invocation captures that worker's *own current* thread count, sets
`rxode2::setRxThreads(rxThreads)`, runs the original `FUN`, and restores
the captured value via `on.exit()` — applied identically whether the task
executes in the main process (`lapply`/sequential `future_lapply`) or
inside a `multisession` worker.

**Correction from review (2026-08-23):** the first draft set the thread
count on task entry but never restored it, and `rxThreads = NULL` left
`FUN` completely unwrapped. Since `multisession` workers are commonly
*reused* across separate `.plap()` calls within one session (`future`
does not tear a worker down just because the plan is switched away and
back), a later call with `rxThreads = NULL` on a worker that previously ran
a task with `rxThreads = 4` would silently inherit that `4` — a real,
session-lifetime state leak, not a one-off bug. The per-task
capture/set/restore pattern above closes this: each task's `on.exit()`
returns its worker to whatever thread count it had *before* that specific
task, regardless of what an earlier task on the same persistent worker
requested.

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

`resolveRxThreads(workers, rxThreads)` validates **both** arguments
(`.validateWorkers(workers)` then `.validateRxThreads(rxThreads)`, in that
order, as its first two statements) rather than only `rxThreads` —
otherwise a caller with an invalid `workers` value could reach
`.resolveEffectiveWorkers()`'s `as.integer(workers)` coercion with garbage
input (producing `NA`/coercion warnings) before `.withWorkerPlan()` ever
gets a chance to raise its own clean validation error. Because
`resolveRxThreads()` now validates `workers` itself and is always called
first inside `.withWorkerPlan()`, `.withWorkerPlan()` no longer needs its
own separate `.validateWorkers(workers)` call at the top — one validation
path, not two.

`.resolveEffectiveWorkers()` is also `@export`ed (despite the dot-prefixed,
"internal-style" name — matching the existing convention `.validateWorkers`/
`.withWorkerPlan`/`.plap` already use in this package) so consumer packages
can report the *true* effective worker count in their own status output
(e.g. reflecting an ambient parallel plan even when their own `workers`
argument is `NULL`), rather than only being able to say "sequential" /
"parallel (N)" from their own `workers` argument alone.

**Integer-overflow safety:** the guard's product
(`effectiveWorkers * effectiveRxThreads`) must be computed with `as.double()`
on both operands before multiplying, not left as `integer * integer`. Two
valid, individually-reasonable-looking large integers (e.g. `workers =
50000L, rxThreads = 50000L`) overflow `.Machine$integer.max` under integer
arithmetic, silently producing `NA_integer_` with a coercion warning; the
subsequent `if (NA > totalCores)` then throws R's own unhandled `missing
value where TRUE/FALSE needed` instead of the intended `cli::cli_abort()`
message. Comparing as `double` avoids this for any realistic input.

### `nlmixr2boot::runBootstrap()` / `modelBootstrap()`

New `rxThreads = NULL` parameter on both, appended after `workers` (which
is already the last parameter in both of their current signatures, so this
does not change any existing positional-call binding), documented
identically to `.withWorkerPlan()`'s `rxThreads`. Passed straight through
to `nlmixr2utils::resolveRxThreads()` and on to `.withWorkerPlan()` /
`.plap()`.

### `nlmixr2scm::runSCM()`

Same addition, same semantics: new `rxThreads = NULL` parameter, documented
identically (mirrors `runSCM()`'s existing `@param workers` doc block).
**Unlike `nlmixr2boot`, `runSCM()`/`forwardSearch()`/`backwardSearch()`/
`.fitCandidatePairs()` all have several existing parameters *after*
`workers`/`context_pairs`/etc. today — `rxThreads` must be appended as the
very last formal parameter on each of these four signatures, never inserted
in the middle, or any existing caller passing arguments positionally past
that point (e.g. `confirm`, `profileInit`, ...) would silently have those
values shifted onto the new parameter instead.**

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

- `effectiveWorkers <= 1` (true sequential — whether from `workers = 1`
  explicitly, or `workers = NULL` with a sequential ambient plan) → the
  numeric guard comparison in step 6 is skipped entirely, regardless of
  `effectiveRxThreads` or `totalCores`. The informational line from step 5
  still prints. This is unconditional, not a fallback for an unknown core
  count — see the "Correction from review" note under
  `.withWorkerPlan()` above.
- Guard fires (`effectiveWorkers > 1` and the product exceeds `totalCores`)
  → `cli::cli_abort()`, `expr` never evaluated, no plan change, no
  thread-count mutation (the abort happens before the `on.exit`/plan-switch,
  so there's nothing to restore).
- `future` not installed → existing behavior (warn, ignore `workers`, run
  sequentially) is preserved; `rxThreads` is still validated and applied via
  `rxode2::setRxThreads()` directly (no need for `future` to control rxode2
  threading in a plain sequential run) with its own `on.exit` restore.
- `parallel::detectCores()` / `future::availableCores()` both return `NA`
  (can happen in some sandboxed/CI environments) → skip the numeric
  comparison in step 6 regardless of `effectiveWorkers`, still print the
  informational line noting the core count is unknown.
- Invalid `workers` or `rxThreads` → `cli::cli_abort()` immediately via
  `resolveRxThreads()`'s internal `.validateWorkers()`/`.validateRxThreads()`
  calls, before any resolution logic runs.

## Breaking-change note

Because the guard now genuinely enforces `effectiveWorkers * effectiveRxThreads
<= totalCores` whenever `effectiveWorkers > 1`, and rxode2's own default
thread count (`getRxThreads()`, ~50% of the machine's cores) was never
designed with the assumption that multiple worker processes would each run
a copy of it simultaneously — **any existing call with `workers > 1` or
`workers = "auto"` that does not also set `rxThreads` explicitly will, on
most real multi-core machines, now abort** where it previously ran (silently
oversubscribed). This is the intended effect of the feature (surfacing a
pre-existing, silent oversubscription risk rather than a new one), not a
regression to engineer around, but it must be called out explicitly:

- `NEWS.md` in `nlmixr2utils`, `nlmixr2boot`, and `nlmixr2scm` each need a
  "Breaking change" bullet: existing `workers > 1` / `workers = "auto"`
  callers should add `rxThreads` (e.g. `rxThreads = 1`) to keep running as
  before.
- Every existing test in `nlmixr2utils/tests/testthat/test-utils.R` that
  uses `workers = "auto"` or `workers = 2` (not just the one test whose
  rationale comment goes stale) must be checked against this and given an
  explicit `rxThreads` value if it would otherwise become
  machine-dependent — audit the whole file, not only the tests this feature
  adds.

## Testing plan

**Portability requirement:** no test may depend on the real test machine's
actual core count to decide whether the guard fires or not — that produces
tests that pass on some CI runners and fail on others (e.g. `workers =
totalCores, rxThreads = totalCores` does not exceed the limit at all when
`totalCores == 1`, and deliberately spawning `workers = totalCores`
multisession processes in a test is slow and can hit environment process
limits). Guard-fires tests must instead mock `.resolveTotalCores()` to a
small fixed value via `local_mocked_bindings()` (same-package mocking in
`nlmixr2utils`'s own tests; `.package = "nlmixr2utils"` cross-package
mocking in `nlmixr2boot`'s/`nlmixr2scm`'s), then use small fixed `workers`/
`rxThreads` values whose product deterministically exceeds the mocked
total — independent of the real machine.

`nlmixr2utils` (new/updated tests in its own test suite):

- `resolveRxThreads()`: `NULL` returns current `getRxThreads()`; explicit
  integer passes through; `"auto"` divides `totalCores` by
  `effectiveWorkers` correctly (including rounding down and the
  minimum-1 floor); invalid `workers` is rejected (not just invalid
  `rxThreads`).
- `.withWorkerPlan()`: with `.resolveTotalCores()` mocked to a small fixed
  value, guard fires (`cli_abort`) when `effectiveWorkers > 1` and the
  product exceeds it; does not fire when `effectiveWorkers <= 1` **even
  when the product would otherwise exceed it** (this is the case the
  original design got wrong — a dedicated test must cover it, not just the
  "does not fire when under the limit" case); fires correctly when
  `workers = NULL` but an ambient parallel plan is already active (set up
  test with `future::plan()` inside the test, restored after); restores
  `rxode2::getRxThreads()` after the call via `on.exit`, including when
  `expr` throws; product computed as `double` does not error on inputs near
  `.Machine$integer.max`.
- `.plap()`: `rxThreads` propagates — set up a `FUN` that returns
  `rxode2::getRxThreads()` and confirm the returned value matches what was
  requested, both under `sequential` and `multisession` plans; **and**
  restores per-task — call `.plap()` with `rxThreads = N` on a
  `multisession` plan, then call it again with `rxThreads = NULL` on the
  *same* plan (same persistent workers) and confirm the second call's `FUN`
  does not observe `N` (i.e. the workers were restored, not left at `N`).

`nlmixr2boot` (new/updated tests in `tests/testthat/test-bootstrap.R`):

- With `.resolveTotalCores()` mocked, `runBootstrap(workers = 2L, rxThreads
  = <mocked total + 1>, ...)` throws with the guard message.
- `runBootstrap(workers = 1L, rxThreads = 1L, ...)` still runs successfully
  (regression check that the new parameter doesn't break the existing
  sequential path already covered by prior tests).
- Console output includes the effective workers/threads line with the
  *exact* resolved numbers (not just a substring match on the word
  "Workers" — assert the specific values the test itself set up, so the
  test would actually fail if the reported numbers were wrong or
  contradictory).

`nlmixr2scm` (new/updated tests in `tests/testthat/test-scm.R`):

- Same mocked-guard-fires / guard-does-not-fire / exact-console-output
  checks as `nlmixr2boot`'s, applied to `runSCM(workers=, rxThreads=)`.
- `rxThreads` propagation reaches `.fitCandidatePairs()`'s `.plap()` call
  for **both** the forward and backward search paths — as **two separate
  tests**, one with `searchType = "forward"` and one with `searchType =
  "backward"` (not the combined default `"scm"` search type, where a
  mocked/empty forward result can legitimately leave zero candidates for
  backward search to test, meaning the backward `.plap()` call may never
  execute at all and the test would falsely appear to pass). Do not wrap
  the `runSCM()` call in `try(silent = TRUE)` to suppress unrelated errors
  from an under-specified mock — if the mock needs to return more than an
  empty `list()` for the surrounding code to proceed without erroring,
  make the mock return whatever minimal structure is actually needed and
  let a genuine failure fail the test loudly.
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

## Verification and environment notes (added from review, 2026-08-23)

- **Windows shell:** this development environment's shell tooling runs R
  commands through either Git Bash (POSIX `sh`) or PowerShell, not both
  identically — a `VAR=value Rscript ...` shell-prefix pattern only works
  under the former. All verification commands in the implementation plan
  set environment variables via `Sys.setenv()` *inside* the `-e` R
  expression instead, so they run correctly regardless of which shell tool
  executes them.
- **Final verification should include `devtools::check()`** (or `R CMD
  check`) on all three repos, not only `devtools::test()` — and, at least
  once, a manual run with `_R_CHECK_LIMIT_CORES_=true` set beforehand, to
  directly confirm the fix to Blocking Issue 1 (a policy-shrunk
  `future::availableCores()` no longer produces a false-positive abort in
  the default sequential case) against a real, not mocked, environment.
- **Reverse dependencies genuinely not in scope** (`nlmixr2sir`,
  `nlmixr2llp`, `nlmixr2sse`): not modified or tested as part of this round.
  The step-9 broadcast in `.withWorkerPlan()` gives them the guard and
  best-effort propagation automatically, but this has not been verified
  against their actual code in this round — flag to the user as a
  reasonable follow-up, not a silent scope expansion.
