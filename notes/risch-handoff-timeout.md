# RischIntegrate handoff: a time limit for `risch_integrate`

SymJIntegrate combines RischIntegrate with SymJOSR. When one backend fails it tries the
other, so a slow failure in RischIntegrate costs the whole call. RischIntegrate has no time
limit, and that is now the largest cost in SymJIntegrate's `method = :auto`. This note
asks for a `timeout` keyword.

- **Versions:** RischIntegrate main at 6b63a22. The measurements below come from SymJOSR's
  recorded comparison (`SymJOSR.jl/notes/risch-comparison`, RischIntegrate 1.5.1, a 60 s
  limit enforced by killing the worker process).
- **Caller:** `SymJIntegrate._risch` in `src/backends.jl`, which calls
  `RischIntegrate.risch_integrate(f, x; sign = oracle, ...)` on SymJ `Sym`s.

## Why it matters

In SymJIntegrate's `:auto` mode, SymJOSR goes first on non-rational integrands and
RischIntegrate is the fallback. So RischIntegrate mostly sees the problems SymJOSR could
not do, and those are the problems where it is slowest to fail.

In the recorded run, 198 of the 1,697 RischIntegrate calls hit the 60 s limit. By the kind
of integrand (`SymJIntegrate/bench/policy.jl`):

| Integrand | Problems | RischIntegrate timeouts | Median time of a RischIntegrate failure |
|---|---|---|---|
| Rational in x | 135 | 3 | 3.3 s |
| Trig or hyperbolic function of x | 1,164 | 175 | 21.4 s |
| Other, at most 20 leaves | 167 | 0 | 0.4 s |
| Other, more than 20 leaves | 251 | 20 | 7.9 s |

Replaying the run with a limit on RischIntegrate, under SymJIntegrate's `:auto` policy
(RischIntegrate first only for rational integrands):

| Limit on RischIntegrate | Solved (of 1,693) | Total hours |
|---|---|---|
| none (60 s, as recorded) | 1,350 | 3.76 |
| 30 s | 1,348 | 2.96 |
| 10 s | 1,344 | 2.11 |
| 5 s | 1,335 | 1.80 |
| 2 s | 1,306 | 1.57 |

A 10 s limit loses 6 problems and saves 44% of the time.

A caller can't add this from outside. Julia can't interrupt a task safely, and running
`risch_integrate` on a separate task and abandoning it leaves it running, using CPU and
holding its locks (the `HYP_MOD`/`HYP_NF` lock in `hyperelliptic.jl`).

## The request

```julia
risch_integrate(f, x; timeout = Inf, sign = ..., ...)
```

- **Scope:** the limit covers the outermost call, including the answer check (`verify`)
  and the retries (`expr_retry`, `wide_consts`, step BR's second attempt). Nested calls
  (u-substitutions, `integrate` of sub-integrands, parts) use the time that remains; they
  don't start a new limit.
- **Where it lives:** a `deadline::Float64` field of `CallState` seems the natural home.
  The outermost call already makes one in `in_call_state`, it's per call and per task (the
  ScopedValue `CALL_STATE`), and every step can reach it with `call_state()`. A
  module-level `Ref` like SymJOSR's would not be safe across tasks, for the reasons in
  the header of `call_state.jl` (SymPy #10450).
- **Checks:** a cheap `check_deadline()` at the places that loop or recurse:
  - entry to `risch_integrate` and the tower and monomial integration steps;
  - each iteration of the RDE/Risch structure loops (`risch_de.jl`, `parametric_rde.jl`);
  - each candidate in the substitution searches (`u_substitution.jl`,
    `euler_substitutions.jl`, `reciprocal_subst.jl`);
  - each constant-field extension attempt (`constant_fields.jl`, `flat_constants.jl`).

  Time spent inside a single SymJ call (`factor`, `cancel`, a resultant) can't be
  interrupted. That's acceptable if the check runs between such calls.
- **Signal:** a distinct exception, for example `struct TimedOut <: Exception end`
  (exported or documented). It must not be `NotElementary`. SymJIntegrate and SymJ's
  definite-integral code read `NotElementary` as a proof, and fall back to an unevaluated
  integral or differentiation under the integral sign. A timeout must read as "no answer",
  like `RischNotImplemented`.
- **`integrate(ex, x; timeout)`** on the generic entry point, passed through to
  `risch_integrate`, would be welcome too.

## How SymJIntegrate will use it

`Options` gets a `risch_timeout`, possibly 10 s when RischIntegrate is the fallback and no
limit when it goes first (rational integrands, definite integrals). `_core` will treat
`TimedOut` as a failure and try the other backend. Until then, SymJIntegrate's tests can
check for the keyword with `:timeout in Base.kwarg_decl(...)`, as SymJ's glue already
does for `sign` (`_has_oracle` in `src/glue.jl`).

## A test

From the recorded run: integrands where RischIntegrate hit the 60 s limit, for example in
the trig sections (4.x). The worker script `SymJOSR.jl/notes/risch-comparison/worker.jl`
reproduces them. With `timeout = 2.0`, the call should return or throw `TimedOut` within
about 2 s plus the length of one uninterruptible step.
