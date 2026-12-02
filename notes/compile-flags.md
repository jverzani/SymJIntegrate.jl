# Compilation in a session's first integrals: routes to precompile

From SymJIntegrate's 2026-12-02 benchmark (`bench/results-2026-12-02.tsv.gz`, from
`bench/worker.jl` with `bench/driver.py`). There were 1,693 RUBI test problems in 3 Julia
sessions (shards) of about 565 problems each. Julia 1.13.4, current `main` of SymJ, SymJOSR
and RischIntegrate.

A call whose first run took over 1 s was run again in the same session. The difference
between the two runs is about the compilation the first run paid. `bench/compile_report.jl`
prints the full lists, grouped by the functions in the integrand:

```bash
gunzip -k bench/results-2026-12-02.tsv.gz
julia --project=. bench/compile_report.jl bench/results-2026-12-02.tsv 3
```

## Why it matters

Compilation counts toward both backends' time limits. Of the calls that were solved but
took over 10 s on their first run, 19 RischIntegrate calls and 31 SymJOSR calls took under
10 s on the second. In a fresh session, those integrals time out under a 10 s limit. That
was one reason to raise SymJOSR's default limit to 30 s; RischIntegrate's limit as the
fallback stays at 10 s.

## Totals

| | Calls with ≥ 3 s of compilation | Their compilation, all 3 sessions |
|---|---|---|
| RischIntegrate, through SymJIntegrate (`method = :risch`) | 130 | 1,044 s (about 350 s per session) |
| SymJOSR, through SymJIntegrate (`method = :osr`) | 115 | 794 s (about 265 s per session) |

The cost is spread out: the report groups it by 41 sets of functions for RischIntegrate.
No single family dominates. The largest groups for RischIntegrate are:
- algebraic integrands (binomial products with symbolic exponents);
- `cos` with `sec` (powers of `a + a cos`);
- `cos`, `cot`, `log` and `asin`;
- then `atan`, `sin`, `sec`, `csc`, `asinh`, `atanh` and `tan`.

For SymJOSR they are `atanh`, `sec`, `tan`, `asin`, `acosh`, products of `cos` and `sin`,
`asinh`, and `cosh` with `sinh`.

## RischIntegrate: the largest single costs

| Compilation (s) | First run → second (s) | Result | Integrand | Problem |
|--:|--:|---|---|---|
| 29.0 | 29.3 → 0.3 | verified | `(a*csc(f*x + e))^m*(b*cot(f*x + e))^n` | 4.4.0-(a-trg)^m-(b-cot)^n #52 |
| 26.3 | 67.8 → 41.5 | wrong | `log((F^((d*x + c)*e))^n*b + π)` | 3.5-Logarithm-functions #128 |
| 24.0 | 25.6 → 1.6 | unevaluated | `(A + B*cos(d*x + c))*(a + a*cos(d*x + c))^(5/2)*sec(d*x + c)^(7/2)` | 4.2.3.1-(a+b-cos)^m-(c+d-cos)^n-(A+B-cos) #514 |
| 19.4 | 20.0 → 0.6 | verified | `cos(b*x^n + a)*x^(-n - 1)` | 4.2.12-(e-x)^m-(a+b-cos(c+d-x^n))^p #79 |
| 18.8 | 22.3 → 3.5 | unevaluated | `(a^2*c*x^2 + c)/atan(a*x)^3` | 5.3.4-u-(a+b-arctan(c-x))^p #611 |
| 16.8 | 24.6 → 7.8 | unevaluated | `(b*x + a)^m*(d*x + c)^(-m - 4)*(f*x + e)^p` | 1.1.1.3-(a+b-x)^m-(c+d-x)^n-(e+f-x)^p #3126 |
| 14.7 | 22.0 → 7.3 | notelementary | `(a + asinh(c*x)*b)^2/((c^2*d*x^2 + d)^(5/2)*x^3)` | 7.1.4a-(f-x)^m-(d+c^2-d-x^2)^p-(a+b-arcsinh(c-x))^n #247 |
| 14.0 | 19.2 → 5.2 | unevaluated | `(A + B*cos(d*x + c))*(a + a*cos(d*x + c))^(3/2)*sec(d*x + c)^2` | 4.2.3.1-(a+b-cos)^m-(c+d-cos)^n-(A+B-cos) #87 |
| 13.9 | 14.0 → 0.1 | verified | `log(a*tanh(x))` | 3.5-Logarithm-functions #208 |
| 13.8 | 17.0 → 3.2 | unevaluated | `sqrt(a + b*cot(x)^2)` | 4.4.7-(d-trig)^m-(a+b-(c-cot)^n)^p #23 |
| 13.7 | 17.3 → 3.6 | notelementary | `(a + im*a*cot(f*x + e))^2*(d*x + c)^m` | 4.4.10-(c+d-x)^m-(a+b-cot)^n #32 |
| 13.3 | 38.5 → 25.2 | wrong | `log(((b*x + a)^p*(d*x + c)^q*f)^r*e)^2/(b*x + a)^3` | 3.2.3-u-log(e-(f-(a+b-x)^p-(c+d-x)^q)^r)^s #22 |

## SymJOSR: the largest single costs

| Compilation (s) | First run → second (s) | Result | Integrand | Problem |
|--:|--:|---|---|---|
| 15.2 | 15.4 → 0.2 | verified | `sinh(b*x^2 + a)/x^2` | 6.1.3-(e-x)^m-(a+b-sinh(c+d-x^n))^p #6 |
| 13.9 | 15.5 → 1.6 | verified | `(a + b*cosh(f*x + e))^3*(d*x + c)^m` | 6.2.1-(c+d-x)^m-(a+b-cosh)^n #179 |
| 13.6 | 15.6 → 2.0 | verified | `(a + im*a*tan(d*x + c))^3/(e*sqrt(e*sec(d*x + c))*sec(d*x + c))` | 4.3.1.2-(d-sec)^m-(a+b-tan)^n #206 |
| 13.6 | 14.3 → 0.7 | unevaluated | `cos(d*x + c)/(a*sin(d*x + c) + b*tan(d*x + c))^2` | 4.7.2-trig^m-(a-trig+b-trig)^n #259 |
| 13.5 | 15.8 → 2.3 | unevaluated | `(a + atanh(c*x^3)*b)/(e*x + d)` | 7.3.3-(d+e-x)^m-(a+b-arctanh(c-x^n))^p #34 |
| 13.1 | 18.1 → 5.0 | verified | `(d*e*x + c*e)^3/(a + asinh(d*x + c)*b)^(7/2)` | 7.1.5-Inverse-hyperbolic-sine-functions #223 |
| 13.1 | 15.3 → 2.2 | verified | `(a + atan(c*x^3)*b)^2/x` | 5.3.2-(d-x)^m-(a+b-arctan(c-x^n))^p #120 |
| 13.0 | 15.2 → 2.2 | verified | `sqrt(c - c/(a^2*x^2))*x^2*exp(2*acoth(a*x))` | 7.4.2-Exponentials-of-inverse-hyperbolic-cotangent-functions #887 |
| 12.2 | 14.1 → 1.9 | wrong | `(c*(d*sec(f*x + e))^p)^n/(a + b*sec(f*x + e))^2` | 4.5.2.1-(a+b-sec)^m-(c+d-sec)^n #244 |
| 12.2 | 13.0 → 0.8 | verified | `tanh(x)^5/(a + b*sech(x)^2)^(5/2)` | 6.5.7-(d-hyper)^m-(a+b-(c-sech)^n)^p #212 |
| 11.8 | 15.3 → 3.5 | wrong | `(a + asin(c*x)*b)^2*x^4/(-c^2*d*x^2 + d)^3` | 5.1.4a-(f-x)^m-(d-c^2-d-x^2)^p-(a+b-arcsin(c-x))^n #201 |
| 11.7 | 12.5 → 0.8 | unevaluated | `csch(x)^2/(a + b*sech(x))` | 6.5.3-Hyperbolic-secant-functions #65 |

## Where a workload would go

- **RischIntegrate's own workload** (`src/precompile.jl`, step PC) runs on `Expr` terms.
  It compiles the algebra over ℚ, ℚ(i) and the parameter fields that every term type
  shares. Its precompile time is already long, so adding to it costs little that anyone
  would notice. Candidates from the table, in its `Expr` form:
  - powers of trig functions with symbolic exponents (`(a csc(x))^m (b cot(x))^n`);
  - `cos(b xⁿ + a) x^(-n-1)`;
  - `log(a tanh(x))`;
  - `cosh(x) log(cosh(x)² + 1)²`;
  - `(c + a² c x²)/atan(a x)³`;
  - trig products under `sqrt(a + a cos(x))`;
  - `x/(a + b cos(x)²)²`;
  - binomial products `(a + b x)^m (c + d x)^n (e + f x)^p` with symbolic exponents.
- **SymJIntegrate's workload** (`src/specialfunctions.jl`, `method = :risch` on SymJ terms)
  compiles RischIntegrate's routes for `Sym` terms. The same families could be added
  there. It runs during this package's precompilation, which is also already long.
- **SymJOSR** has no precompile workload. Its rules are data downloaded at run time, so a
  workload would need the rules at precompile time, from the cached download or a small
  bundled subset. The first SymJOSR call of a session also loads the rules (about 6 s),
  apart from the compilation measured here.

This compilation is per session, not per problem: the first problem in a session to take
a route pays for it. The lists show which routes are uncovered, not their exact costs.
