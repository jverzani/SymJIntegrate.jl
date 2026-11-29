# SymJOSR handoff: a `timeout` keyword for `SymJOSR.integrate`

SymJIntegrate calls `SymJOSR.integrate` as one of its two backends and needs to limit its
time. `SymJOSR.integrate` has no keyword for that, so SymJIntegrate sets SymJOSR's
internal deadline directly. This note asks for the keyword, and for a task-safe deadline.

- **Versions:** SymJOSR main at 614039d.
- **Caller:** `SymJIntegrate._osr` in `src/backends.jl`, with a default of 10 s
  (`SymJIntegrate.Options(timeout = ...)`).

## What SymJIntegrate does now

```julia
function _osr(f::Sym, x::Sym, timeout::Float64)
    R = SymJOSR.load_rules()
    old = SymJOSR._DEADLINE[]
    SymJOSR._DEADLINE[] = min(old, time() + timeout)
    try
        SymJOSR.integrate(f, x; rules = R)
    catch err
        err isa InterruptException && rethrow()
        err isa SymJOSR.TimedOut && return nothing
        nothing
    finally
        SymJOSR._DEADLINE[] = old
    end
end
```

This depends on three internals: `_DEADLINE`, `TimedOut`, and the fact that
`integrate` lets `TimedOut` through (it catches only `GiveUp` and `Cycle`). The test-suite
runner, `_check` in `src/testsuite.jl`, does the same thing.

## The request

1. **A keyword**, with the same scope as `_check`'s limit:

   ```julia
   SymJOSR.integrate(f, x; rules = load_rules(), trace = false, timeout = Inf)
   ```

   On timeout, return `nothing`, as for "no rule applied". `integrate` already returns
   `nothing` for `GiveUp` and `Cycle`, and SymJIntegrate treats every `nothing` the same
   way. Alternatively, throw a documented `SymJOSR.TimedOut`. Either is fine if it's
   documented; returning `nothing` is simpler for callers. With `trace = true`, the
   NamedTuple could say why it stopped (`status = :timeout`).

2. **A task-safe deadline.** `_DEADLINE` (and `_RULESET`, `_TRACE`, `_DEPTH`, `_STACK`) are
   module-level `Ref`s. Two `integrate` calls on different tasks or threads share them. One
   call's deadline cuts the other short, or its `finally` restores the wrong value.
   RischIntegrate had the same problem and moved its per-call state into a ScopedValue
   (`CALL_STATE` in RischIntegrate's `src/call_state.jl`; SymPy #10450). A ScopedValue
   holding `(rules, trace, deadline, depth, stack)`, set by the outermost `integrate`, would
   do the same here. Nested `integrate` calls, if any, should keep the outer deadline.

   SymJIntegrate itself runs one integral at a time, so this is not urgent for it. It
   matters if SymJ or its users integrate on several threads.

3. **Granularity is already good.** `_check_deadline()` runs on entry to `_int`, once per
   rule tried, and once per candidate match. The time that can't be interrupted is inside
   guards (`simplify` in `_eq`, `PosQ`, ...) and in `_tidy_result`. If a 10 s limit
   overruns noticeably in practice, a check in the slowest guards would help.

## How SymJIntegrate will use it

`_osr` becomes `SymJOSR.integrate(f, x; rules = R, timeout)`, and the save/restore of
`_DEADLINE` goes. SymJIntegrate will check that the keyword exists (`:timeout in
Base.kwarg_decl(...)`) during the transition.

## A test

```julia
using SymJ, SymJOSR
@syms x
t = @elapsed r = SymJOSR.integrate(sqrt(tan(x)), x; timeout = 1e-3)
r === nothing && t < 1.0
```

(`sqrt(tan(x))` takes several seconds in SymJOSR: 10.2 s on first use in SymJIntegrate's
probes, rule loading included. With a limit of 1 ms it should stop at the first check.)
