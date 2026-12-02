# SymJIntegrate

[![Build Status](https://github.com/jverzani/SymJIntegrate.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/jverzani/SymJIntegrate.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/jverzani/SymJIntegrate.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/jverzani/SymJIntegrate.jl)

Symbolic integration for [SymJ](https://github.com/jverzani/SymJ.jl), combining two
integrators:

* [RischIntegrate](https://github.com/jverzani/RischIntegrate.jl): the Risch algorithm,
  with extensions for special functions. It takes SymJ's assumptions (a sign oracle), so
  answers come by cases on the signs of parameters, and it proves non-elementarity.
* [SymJOSR](https://github.com/jverzani/SymJOSR.jl): RUBI's rules, from
  OpenSymbolicRules. It covers more and is faster, with usually smaller answers, but they
  are generic (over ℂ, no cases).

```julia
using SymJ, SymJIntegrate
@syms x a
integrate(x * sin(x), x)                  # SymJOSR
integrate(1 / (x^2 + a), x)               # RischIntegrate: cases a < 0, a > 0
integrate(exp(-x^2), (x, -Inf, Inf))      # definite: sqrt(π)
integrate(sin(x)^3, x; method = :risch)   # one backend only
```

Not registered: SymJ and SymJOSR come from GitHub through `[sources]` (Julia 1.12+).

## How the backends are combined

Everything SymJ does around an integral (assumptions; piecewise, `heaviside`, `dirac`,
`abs`; unknown functions; answers by cases on parameter signs; `log|u|` over ℝ; definite
integrals by limits, principal values, residues and the like) is the glue code moved from
SymJ's `SymJRischIntegrateExt` (`src/glue.jl`). Where it needs the antiderivative of a plain
integrand it calls `_core` (`src/backends.jl`), which tries the backends in turn:

* `method = :auto` (default): RischIntegrate first when the integrand is rational in `x`,
  SymJOSR first otherwise; the other as the fallback.
* Definite integrals and `dsolve` (through `SymJ._INTEGRATOR`) with `:auto`: RischIntegrate
  first for every integrand, and SymJOSR only when RischIntegrate fails without proving
  `NotElementary`. Their limits at the ends and checks for jumps want real, continuous
  antiderivatives; SymJOSR's generic ones (complex `atanh`, `EllipticF`,
  `gamma(1/3, -x^3)`) broke 20 of SymJ's tests there.
* `:risch`, `:osr`: one backend. `:risch_osr`, `:osr_risch`: a fixed order.
  `:shortest`: both, the smaller answer.
* SymJOSR's answers are checked numerically (`check = true`); one that fails is used only
  if the other backend has nothing. SymJOSR has a time limit (`timeout = 10.0` seconds).
* With no answer, RischIntegrate's exception is thrown (`NotElementary` when it proved
  there is no elementary antiderivative; the definite-integral code relies on it).

The rule for `:auto` comes from replaying SymJOSR's recorded comparison of the two
backends (`notes/risch-comparison`: 1,693 problems from RUBI's test suite, 60 s limit)
with `bench/policy.jl`:

| policy | solved | hours |
|:--|--:|--:|
| RischIntegrate only | 844 | 6.60 |
| SymJOSR only | 1,212 | 1.35 |
| RischIntegrate, then SymJOSR | 1,350 | 7.48 |
| SymJOSR, then RischIntegrate | 1,350 | 3.67 |
| RischIntegrate first if rational (`:auto`) | 1,350 | 3.76 |
| the same, RischIntegrate limited to 10 s | 1,344 | 2.11 |

RischIntegrate was faster only on rational integrands (median 0.55 s against 0.74 s),
not on small integrands generally. Most of the remaining time is RischIntegrate's
timeouts when it is the fallback: a time limit in RischIntegrate would halve it.

## Status and open questions

* **Transition from SymJ's extension.** SymJ still has `SymJRischIntegrateExt`, loaded
  with RischIntegrate. This package defines its own `integrate` (not methods of
  `RischIntegrate.integrate`), and leaves the methods the extension defines on
  RischIntegrate's functions (`clausen2(::Sym)`, `diff` of an `IntegralWithRootSums`, ...)
  to it while it exists (`_SYMJ_RISCH_EXT`). Once the extension is removed from SymJ,
  SymJ's own uses (`dsolve` through `SymJ._INTEGRATOR`) are set by this package.
* **Tests.** `test/symj_suite.jl` is SymJ's test file for the extension, run with
  `method = :risch` (the old behavior) and `method = :auto`; `test/backends.jl` tests the
  combination. `SYMJINTEGRATE_SUITE=risch|auto|both|none` picks the suite runs.
  With `:risch` all 505 pass; with `:auto` 503, 2 marked broken: SymJOSR's `∫ log|x² - y²| dx` is an
  `atanh` form, real only for |x| < y (NaN at x = 4, y = 3), which the numeric check, at
  points in one region, passes.
* **Over ℝ or over ℂ.** SymJOSR's answers have no cases on parameter signs; with SymJOSR
  first, `∫ 1/(a + b cos x)^2 dx` is a generic formula where RischIntegrate gave cases.
  Its answers can also be real on only part of the line (the `atanh` above): a check at
  points of both signs and outside the unit interval, or RischIntegrate first when the
  integrand has `abs` or parameters, are possible remedies.
* **SymJOSR's rules** are downloaded on first use (about 6 s to load).
* **Time limits.** SymJOSR's `timeout` keyword (SymJOSR #39) is used when the installed
  SymJOSR has it; with an older one this package sets its session-wide deadline.
  RischIntegrate's (#223, from its `main` until released) likewise, as `risch_timeout`:
  by default none when it goes first, 10 s when it is the fallback.
* **RischIntegrate main**: of the regressions since 1.5.1
  (`notes/risch-handoff-main-regressions.md`), one is left: ∫₀^π x sin x/(1 + cos² x) dx
  comes out as a float, not `π^2/4` (the exact check is `@test_broken`). See `notes/handoff.md`.
