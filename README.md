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

## Comparison on Rubi's test suite

On a stratified sample of 2990 problems from Rubi's integration test suite (about 72,000
problems), with each answer checked numerically (F′ = f at two points) and the counts
weighted to estimate the share of the whole library (2026-12-04, 60 s a problem):

| System | Verified (of 2990) | Est. % of library | Unevaluated | Wrong | Unverified | Timed out | Error | Total time | Median (verified) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SymJIntegrate | 2764 (92.4%) | 93.0% | 135 | 41 | 19 | 4 | 27 | 99 min | 0.32 s |
| RischIntegrate (`Expr` terms) | 2404 (80.4%) | 79.9% | 540 | 0 | 1 | 44 | 1 | 131 min | 0.11 s |
| Giac | 1610 (53.8%) | 53.9% | 1162 | 48 | 6 | 45 | 119 | 68 min | 0.01 s |
| SymPy | 933 (31.2%) | 32.2% | 1171 | 23 | 24 | 828 | 11 | 1035 min | 0.37 s |
| RSSN | 663 (22.2%) | 22.0% | 2304 | 0 | 0 | 15 | 8 | 17 min | 0.01 s |
| Rubi's own answers (a control for the check) | 2587 (86.5%) | 86.1% | 0 | 337 | 66 | 0 | 0 | — | — |

The control row runs the same check on Rubi's own answers, which its authors verified. It
measures what the check misses: answers written over ℂ whose branch at the real points the
check uses differs from the integrand's. Most of SymJIntegrate's "wrong" answers are of
that kind. The setup, versions and how to rerun it are in
[`bench/rubi_sample`](bench/rubi_sample/README.md).

## How the backends are combined

Everything SymJ does around an integral (assumptions; piecewise, `heaviside`, `dirac`,
`abs`; unknown functions; answers by cases on parameter signs; `log|u|` over ℝ; definite
integrals by limits, principal values, residues and the like) is the glue code moved from
SymJ's `SymJRischIntegrateExt` (`src/glue.jl`) and SymJ's definite integrals (`src/definite.jl`). Where it needs the antiderivative of a plain
integrand it calls `_core` (`src/backends.jl`), which tries the backends in turn:

* `method = :auto` (default): RischIntegrate first, with no limit, when the integrand is
  rational in `x`, then SymJOSR. Otherwise a quick try of RischIntegrate
  (`risch_quick = 0.5` seconds), then SymJOSR, then RischIntegrate again if the quick try
  ran out of time or its answer wasn't taken. The quick try's answer is taken only when
  it's plain: one expression, with no parameter's sign left open (that would be an answer
  by cases), no root sums, and no `i` unless the integrand has one. Otherwise SymJOSR's
  generic, checked answer is preferred. `risch_quick = 0` gives SymJOSR first.
* Definite integrals and `dsolve` (through `SymJ._INTEGRATOR`) with `:auto`: RischIntegrate
  first for every integrand, and SymJOSR only when RischIntegrate fails without proving
  `NotElementary`. Their limits at the ends and checks for jumps want real, continuous
  antiderivatives; SymJOSR's generic ones (complex `atanh`, `EllipticF`,
  `gamma(1/3, -x^3)`) broke 20 of SymJ's tests there.
* `:risch`, `:osr`: one backend. `:risch_osr`, `:osr_risch`: a fixed order.
  `:shortest`: both, the smaller answer.
* SymJOSR's answers are checked numerically (`check = true`); one that fails is used only
  if the other backend has nothing. SymJOSR has a time limit (`timeout = 30.0` seconds).
* With no answer, RischIntegrate's exception is thrown (`NotElementary` when it proved
  there is no elementary antiderivative; the definite-integral code relies on it).

The rule for `:auto` and the default limits come from a run of both backends, through
this package, on 1,693 problems from RUBI's test suite (8 from each test file, the sample of
SymJOSR's `notes/risch-comparison`), 2026-12-02, with each backend limited to 30 s and every
answer checked numerically (`bench/driver.py`, `bench/worker.jl`). `bench/policy.jl` replays it
under other policies and limits:

| policy | solved | hours |
|:--|--:|--:|
| RischIntegrate only | 941 | 3.79 |
| SymJOSR only | 1,298 | 1.44 |
| RischIntegrate, then SymJOSR | 1,393 | 4.78 |
| SymJOSR, then RischIntegrate | 1,393 | 3.00 |
| RischIntegrate first if rational | 1,393 | 3.05 |
| the same, SymJOSR 30 s, RischIntegrate as the fallback 10 s (**`:auto`**) | 1,386 | 2.03 |
| the same, SymJOSR 10 s (the old default) | 1,364 | 1.62 |
| the same, SymJOSR 30 s, RischIntegrate as the fallback 5 s | 1,384 | 1.77 |

* **Order.** RischIntegrate first only for rational integrands. It is fast there (median
  0.014 s against SymJOSR's 0.12 s), and it gives answers by cases on parameter signs.
  Elsewhere it is often fast on what it solves, but it fails slowly: 222 of its 257
  timeouts were on trigonometric and hyperbolic integrands.
* **Limits.** A 10 s limit on RischIntegrate as the fallback costs 7 problems and about
  30% of the time. SymJOSR's limit was 10 s, which cost 22 problems; it is now 30 s.
* **A limit bounds a whole `integrate` call.** An answer by cases on parameter signs calls
  a backend once per case. Each call used to get the full limit, so an integral by cases
  took 46 s under a 30 s limit; in the benchmark, 60 RischIntegrate calls ran over 35 s.
  Now each backend has a budget for the call (`_Budget`), which all its calls share.
* **Compilation counts toward both limits.** Of the solved calls that took over 10 s on
  their first run, 19 (RischIntegrate) and 31 (SymJOSR) took under 10 s on a second run in
  the same session. So a session's first integrals can time out where later ones would
  not. `bench/compile_report.jl` lists the routes that compile most.

### The quick try (2026-12-02)

On easy integrals RischIntegrate is much faster than SymJOSR, so the quick try makes them
as fast as with SymJ's old RischIntegrate extension. On harder ones it costs a little time.
In both runs the configurations alternated per problem in one session
(`bench/apostol_compare.jl`; `bench/worker.jl` with `BENCH_CONFIGS=AUTO,AUTO0`, compared by
`bench/compare_configs.jl`):

| | Apostol (175), compiled | RUBI sample (1,693): verified | hours | median s |
|:--|--:|--:|--:|--:|
| SymJ + RischIntegrate (old extension) | 1.8 s, 175 verified | | | |
| `:auto`, quick try (default) | 2.0 s, 175 verified | 1,370 | 2.92 | 1.23 |
| `:auto`, `risch_quick = 0` | 6.3 s, 175 verified | 1,370 | 2.87 | 0.87 |

On the RUBI sample, answers are 3% larger in all where both solve, and the same size on
1,159 of 1,366. Without the plain-answer gate, the quick try lost 47 checked answers
(1,335 against 1,382): it returned RischIntegrate's answers by cases, root sums and
complex forms in place of SymJOSR's checked ones.
Gating on the final answer instead (cases that merge into one answer accepted, the rest
redone with SymJOSR first) verified 12 fewer than SymJOSR first, in 17% more time.

## Status and open questions

* **SymJ's extension is gone.** SymJ #262 removed `SymJRischIntegrateExt`; its glue
  code and its definite integrals (`src/definite.jl`) are here. This package defines its
  own `integrate` (not methods of `RischIntegrate.integrate`), the methods on
  RischIntegrate's functions (`clausen2(::Sym)`, `diff` of an `IntegralWithRootSums`, ...),
  and SymJ's own uses (`dsolve` through `SymJ._INTEGRATOR`).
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
  RischIntegrate's (#223, in 1.6) likewise, as `risch_timeout`:
  by default none when it goes first, 10 s when it is the fallback.
* **RischIntegrate 1.6** from the registry (compat `"1.6"`): the time limit (#223), the
  fixes for its regressions since 1.5.1 (#226, `notes/risch-handoff-main-regressions.md`),
  `domain = :complex` (#226, #227, #229) and the precompile routes (#228).
