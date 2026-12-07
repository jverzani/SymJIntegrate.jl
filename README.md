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
  are generic (over ℂ, no cases). Its rules are loaded on its first use in a session,
  which takes several seconds.

Together they verify more problems than either alone. On 1,693 problems from RUBI's test
suite (8 from each test file, each backend limited to 30 s), RischIntegrate alone verified
941, SymJOSR alone 1,298, and the two together 1,393; see also the comparison below.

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
integrals by limits, principal values, residues and the like) is done here (`src/glue.jl`,
`src/definite.jl`). Where it needs the antiderivative of a plain integrand it calls `_core`
(`src/backends.jl`), which tries the backends in turn:

* `method = :auto` (default): RischIntegrate first, with no limit, when the integrand is
  rational in `x`, then SymJOSR. Otherwise a quick try of RischIntegrate
  (`risch_quick = 0.5` seconds), then SymJOSR, then RischIntegrate again if the quick try
  ran out of time or its answer wasn't taken. The quick try's answer is taken only when
  it's plain: one expression, with no parameter's sign left open (that would be an answer
  by cases), no root sums, and no `im` unless the integrand has one. Otherwise SymJOSR's
  generic, checked answer is preferred. `risch_quick = 0` gives SymJOSR first.
* `:risch`, `:osr`: one backend. `:risch_osr`, `:osr_risch`: a fixed order.
  `:shortest`: both, the smaller answer.
* Definite integrals and `dsolve` (through `SymJ._INTEGRATOR`) with `:auto`: RischIntegrate
  first for every integrand, and SymJOSR only when RischIntegrate fails without proving
  `NotElementary`. Their limits at the ends and checks for jumps want real, continuous
  antiderivatives; SymJOSR's generic ones (complex `atanh`, `EllipticF`,
  `gamma(1/3, -x^3)`) broke 20 of SymJ's tests there.
* SymJOSR's answers are checked numerically (`check = true`); one that fails is used only
  if the other backend has nothing. SymJOSR has a time limit (`timeout = 30.0` seconds).
* With no answer, RischIntegrate's exception is thrown (`NotElementary` when it proved
  there is no elementary antiderivative; the definite-integral code relies on it).

The rule for `:auto` and its default limits come from runs of both backends on Rubi's
test suite in December 2026: `bench/driver.py` records a run, and `bench/policy.jl` replays
it under other rules and limits. The rule may be re-tuned if the backend packages change
significantly.
