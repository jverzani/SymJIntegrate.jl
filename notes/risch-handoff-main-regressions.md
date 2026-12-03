# RischIntegrate handoff: regressions on main since 1.5.1

While I was testing RischIntegrate #223 (`timeout`) with SymJIntegrate, SymJ's integration
suite (`SymJIntegrate/test/symj_suite.jl`, SymJ's extension tests moved there) went from
505 of 505 to 503 of 505 with `method = :risch`. It also went from about 2.5 minutes to
38 minutes. The cause is not #223: RischIntegrate `main` without #223 gives the same
answers and times.

- **Versions:** RischIntegrate main at 6b63a22 (75 commits past v1.5.1) and the
  `risch-timeout` branch (#223), against the registered v1.5.1. SymJ main, SymJIntegrate
  branch `timeouts`, Julia 1.13.4.
- **Calls:** `method = :risch`, so RischIntegrate is the only backend and SymJIntegrate
  passes it no time limit. This is the same glue code as SymJ's `SymJRischIntegrateExt`.
  The extension path wasn't run.

## Repro

```julia
using SymJ, SymJIntegrate
@syms x a
y = SymJ.SymFunction(:y)
integrate(x * sin(x) / (1 + cos(x)^2), (x, 0, SymJ.PI); method = :risch)
SymJ.dsolve(x^2 * y(x) * y''(x) ~ (y(x) - x * y'(x))^2, y(x))
integrate(sin(x^2 + a^2), (a, -sqrt(1 - x^2), sqrt(1 - x^2)), (x, -1, 1); method = :risch)
```

| | v1.5.1 (registered) | main 6b63a22 | #223 branch |
|---|---|---|---|
| ∫₀^π x sin x/(1 + cos² x) dx | `π^2/4` (22 s) | **-2.4674 = -π²/4** (13 s) | the same as main |
| `dsolve(x² y y″ ~ (y - x y′)², y)` | `C2*x*exp(C1/x)` | **`-C1*x*exp(-C2 - exp(C2)/x - 1)`** | the same as main |
| ∫∫ sin(x² + a²) over the unit disc | `RischNotImplemented` (24 s) | `RischNotImplemented` after **935 s** | 975 s |

(The times include compilation in a fresh session.)

1. **A wrong sign.** The definite integral is -π²/4, not π²/4; the integrand is
   non-negative on (0, π). Most likely the antiderivative jumps on the interval (atan of
   cos x), and main's answer has a branch the definite code no longer corrects, or one
   it corrects twice. The value was right in 1.5.1 (SymPy review, round 11, in SymJ's
   tests).
2. **The ODE.** The test checks `r.rhs == C2*x*exp(C1/x)` up to `simplify`. Main's
   `-C1*x*exp(-C2 - exp(C2)/x - 1)` is K x e^(L/x) with K = -C1 e^(-C2-1) and
   L = -e^(C2). For real constants that only gives L < 0, so half of the family is lost,
   not just renamed. The change is in some antiderivative that dsolve uses (it integrates
   through SymJ's internal integrator, RischIntegrate first).
3. **The time.** The double integral still ends in `RischNotImplemented`, but after 15
   minutes instead of 24 s. This one test is where the suite's 36 extra minutes went
   (the "Fresnel integrals" testset). The inner integral, in `a`, has `x` as a
   parameter: some step on main now searches much longer before giving up. With #223,
   SymJIntegrate's `risch_timeout` can't bound this call, because a definite integral
   tries RischIntegrate first with no limit.

A bisect over the 75 commits between v1.5.1 and 6b63a22, with these three calls, should
find the commits.

## Status, 2026-12-02 (RischIntegrate main after #224 and #225)

| | Now |
|---|---|
| ∫₀^π x sin x/(1 + cos² x) dx | **2.4674011002723377**: the right value (π²/4), but a float, not `π^2/4` as in 1.5.1 |
| `dsolve(x² y y″ ~ (y - x y′)², y)` | `C2*x*exp(C1/x)`: fixed |
| ∫∫ sin(x² + a²) over the unit disc | `RischNotImplemented` in 49 s (24 s in 1.5.1; 935 s before #225): fixed |

One open item remains: the definite integral is now inexact. #224 made step PX's
antiderivative continuous (Li(r/θ) for roots |r| < 1). The value at the ends of (0, π)
probably isn't found exactly any more, so SymJ's definite-integral code falls back to a
number. The value is the same with `method = :risch` and `:auto`, since definite
integrals try RischIntegrate first. In SymJIntegrate's tests the exact check is
`@test_broken` ("missing cases (SymPy review, round 11)"), and a numeric check passes.

## Status, 2026-12-03: all fixed

With RischIntegrate main at 5dbf65f (after #226), the definite integral is exactly
`π^2/4` again, in both `method = :risch` and `:auto`. SymJIntegrate's test is back to
`@test … == PI^2 / 4` (PR #5).
