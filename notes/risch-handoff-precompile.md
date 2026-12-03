# RischIntegrate handoff: additions to the precompile workload (step PC)

SymJIntegrate's `:auto` now gives RischIntegrate a quick first try: 0.5 s on any
integrand that isn't rational, before SymJOSR. That makes SymJIntegrate as fast as SymJ's
old RischIntegrate extension on easy integrals. But compilation counts toward that 0.5 s,
so in a fresh session a route that `src/precompile.jl` doesn't cover makes the quick try
fail, and the integral goes to SymJOSR. This note lists the routes still uncovered, for
`precompile.jl` before RischIntegrate is tagged.

- **Versions:** RischIntegrate main at 1d293b9 (after #225), Julia 1.13.4.
- **Script:** `SymJIntegrate/bench/risch_precompile_gaps.jl`, summarized by
  `bench/risch_precompile_report.jl`. The data is in the session scratch, not committed.

## Method

In a fresh session, after the package's own workload has run, each integrand is
integrated twice in a row. The first run minus the second is the compilation it paid.
Three sessions shuffle the integrands in different orders. For each integrand I take the
smallest compilation over the three, which is what no other integrand compiled for it.
Calls are limited to 10 s.

- **Integrands:**
  - the 175 Apostol problems, parsed from `test/test_apostol.jl`;
  - 158 RUBI test integrands that paid ≥ 2 s of compilation in SymJIntegrate's
    2026-12-02 benchmark (`SymJIntegrate/bench/risch_compile_candidates.txt`).
- **`expr` mode:** `risch_integrate(f, :x; build, lift = identity)` on `Expr`, as the
  workload calls it. These gaps belong in `precompile.jl`.
- **`sym` mode:** the same integrands as SymJ terms, through SymJIntegrate. These gaps are
  for SymJIntegrate's own workload; see the end of this note.

## Results, `expr` mode

| | Integrands | With ≥ 0.25 s of their own compilation | That compilation | First call over 0.5 s, second under |
|---|---|---|---|---|
| Apostol | 175 | 5 | 5.5 s | 7 |
| RUBI candidates | 158 | 31 | 46.2 s | 44 |

The last column counts integrands whose quick try fails only on a session's first call.

## Suggested additions

These are the integrands with the most compilation of their own and a short compiled run
time. "Steady" is the second run, which is what each would add to the workload's run
time. Rationals are written with `//` (the RUBI sources had `3 / 2`), and the variable is
`x` throughout.

| Compilation | Steady | Integrand | Source |
|---|---|---|---|
| 9.00 s | 0.15 s | `(a*csc(x))^m * (b*cot(x))^n` | RUBI 4.4.0 #52 |
| 3.76 s | 0.01 s | `1 / (3cos(x) + 4sin(x) + 6)` | RUBI |
| 2.86 s | 0.08 s | `cosh(x) * log(cosh(x)^2 + 1)^2` | RUBI |
| 2.11 s | 0.01 s | `1 / (1 + 2cos(x))` | Apostol #142 |
| 1.38 s | 0.25 s | `((sqrt(3) - 3)x^4 - 2sqrt(3) + 3) / (x^8 - x^4 + 1)` | RUBI (an error, but it compiles the route) |
| 1.33 s | 0.00 s | `cos(x) * exp(2sin(x))` | Apostol #70 |
| 1.24 s | 0.01 s | `sqrt(x^4 + 1) / (1 - x^4)` | RUBI |
| 1.20 s | 0.01 s | `(5 - x) / ((2x + 3)^3 * sqrt(3x^2 + 2))` | RUBI |
| 1.19 s | 0.03 s | `((2n*(p + 1) + 1)*c*x^(2n) + b*(n*p + n + 1)*x^n + a) * (b*x^n + c*x^(2n) + a)^p` | RUBI |
| 1.12 s | 0.00 s | `1 / (coth(x)^3 + 1)` | RUBI |
| 0.92 s | 0.04 s | `b^2 * sqrt(b*x) * (d*x + c)^n * (f*x + e) * x^2` | RUBI |
| 0.73 s | 0.02 s | `tan(x) * sqrt(tan(x)^4 + 1)` | RUBI |
| 0.59 s | 0.03 s | `asin(a*x)^3 / x^3` | RUBI |
| 0.55 s | 0.10 s | `sqrt(a + a*cosh(x)) * x^3` | RUBI |
| 0.52 s | 0.20 s | `x / (a + b*cos(x)^2)^2` | RUBI |
| 0.49 s | 0.02 s | `1/x + (1/x + 1) / (x + log(x))^(3//2)` | RUBI |
| 0.43 s | 0.01 s | `sqrt(3 - x^2) / x` | Apostol #150 |
| 0.42 s | 0.01 s | `1 / (1 + cos(x)/2)` | Apostol #143 |
| 0.38 s | 0.02 s | `1 / log(x)^(1 + n)` | Apostol #172 (in `t`) |
| 0.37 s | 0.05 s | `exp(acsc(a*x))` | RUBI |

As `precompile.jl` entries:

```julia
                # (routes a first call still compiled after this workload, 0.4–9 s each, from
                # SymJIntegrate's quick try of RischIntegrate; its bench/risch_precompile_gaps.jl)
                :((a * csc(x))^m * (b * cot(x))^n), :(1 / (3 * cos(x) + 4 * sin(x) + 6)),
                :(cosh(x) * log(cosh(x)^2 + 1)^2), :(1 / (1 + 2 * cos(x))),
                :(((sqrt(3) - 3) * x^4 - 2 * sqrt(3) + 3) / (x^8 - x^4 + 1)), :(cos(x) * exp(2 * sin(x))),
                :(sqrt(x^4 + 1) / (1 - x^4)), :((5 - x) / ((2x + 3)^3 * sqrt(3 * x^2 + 2))),
                :(((2n * (p + 1) + 1) * c * x^(2n) + b * (n * p + n + 1) * x^n + a) * (b * x^n + c * x^(2n) + a)^p),
                :(1 / (coth(x)^3 + 1)), :(b^2 * sqrt(b * x) * (d * x + c)^n * (f * x + e) * x^2),
                :(tan(x) * sqrt(tan(x)^4 + 1)), :(asin(a * x)^3 / x^3), :(sqrt(a + a * cosh(x)) * x^3),
                :(x / (a + b * cos(x)^2)^2), :(1 / x + (1 / x + 1) / (x + log(x))^(3 // 2)),
                :(sqrt(3 - x^2) / x), :(1 / (1 + cos(x) / 2)), :(1 / log(x)^(1 + n)), :(exp(acsc(a * x))),
```

Together their compiled run times add about 1 s to the workload.

**Optional.** These compile a lot but are slow to run (2–3.5 s each) and end in an error or
`NotElementary`, so they'd mainly compile failure paths:
- `acosh(a*x)/(sqrt(1 - a^2*x^2)*x^3)`: 4.1 s of compilation;
- `(b*x + a)^m*(d*x + c)^(-m - 4)*(f*x + e)^p`: 3.9 s;
- `(B*x^n + A)*(b*x^n + a)^p*(e*x)^m/(d*x^n + c)`: 1.35 s;
- `cos(b*x + a)^3/(d*x + c)^(3//2)`: 0.7 s, with a 2.8 s run.

## Checking the result

After adding them, rerun in SymJIntegrate:

```bash
for s in 1 2 3; do julia --project=. bench/risch_precompile_gaps.jl expr $s DIR/expr_$s.tsv & done; wait
julia bench/risch_precompile_report.jl DIR
```

Then check the counts in the table above, especially "first call over 0.5 s, second
under".

## For SymJIntegrate's own workload (`sym` minus `expr`)

29 integrands paid ≥ 0.25 s more as SymJ terms than as `Expr`. That's compilation for
SymJ's term type and the glue code, which SymJIntegrate's workload (`method = :risch` on
`Sym`) can cover. The largest:
- `sin(x)/sqrt(x + 1)`: 1.8 s;
- the `(B*x^n + A)…` integrand above: 1.8 s;
- `exp(acsc(a*x))`: 1.5 s;
- `x/((8 - d*x^3)*sqrt(1 + d*x^3))`: 1.3 s;
- `sec(x)^3/(a + b*csc(x))`: 1.1 s;
- `cosh(x)*log(cosh(x)^2 + 1)^2`: 1.0 s;
- `(a + b*atanh(c*x))/((e*x + d)*x)`: 0.9 s.

## After #228 (2026-12-03)

RischIntegrate #228 took the ten largest of the twenty: all twenty made its precompilation
55% longer. The rest, and the largest `sym minus expr` gaps, are now in SymJIntegrate's
own workload (`src/specialfunctions.jl`), on SymJ terms. That added about 1.5 s to
SymJIntegrate's precompilation (85.5 s to 86.9 s here).

`sym` mode, RischIntegrate main acd8ec1, three seeds:

| | Apostol: ≥ 0.25 s own compilation | Apostol: first call misses the quick try | RUBI candidates: ≥ 0.25 s | RUBI: misses the quick try |
|---|---|---|---|---|
| SymJIntegrate's workload before | 4 (4.3 s) | 6 | 33 (42.2 s) | 28 |
| with the additions | 0 (1.1 s) | 0 | 24 (22.0 s) | 12 |

What's left is mostly integrands that end in an error, a time-out or `NotElementary`.

### Load order: SymJ invalidates RischIntegrate's precompiled code

Loaded after RischIntegrate, SymJ invalidates much of RischIntegrate's precompiled code,
and a first call then recompiles. In a fresh session, for `(a csc(f x + e))^m (b cot(f x + e))^n`:
- `using SymJ, SymJIntegrate`, or `using SymJIntegrate` alone: 0.26 s;
- `import RischIntegrate; using SymJ, SymJIntegrate`: 35 s, 99.6% of it compilation
  (44% recompilation).

`using SymJIntegrate` loads SymJ first, so it isn't affected. Neither is
`using SymJ, RischIntegrate`. Only someone who loads RischIntegrate before SymJ pays. The
earlier `sym` numbers in this note, before this section, had that order and are inflated.
`bench/risch_precompile_gaps.jl` now loads SymJ first.

From SnoopCompile's `@snoop_invalidations using SymJ`, after `import RischIntegrate`, the
largest SymJ-side invalidators:
- `denominator(::Sym)`: about 23k children. It invalidates RischIntegrate's
  `denominator(::Any)` calls in `has_high_root` and `make_exp`.
- `TermInterface.iscall(::Relation)`: about 12.7k children; `iscall(::Any)` and
  `iscall(::Function)` calls.
- `>=(::Sym, ::Real)`: about 7k; `>=(::Any, ::Int64)` and `>=(::Any, ::UInt64)` calls.
- `convert(::Type{Sym}, ::Sym)`: about 3.5k. `Sym <: Function`, so it covers
  `convert(::Type{<:Function}, ::Function)`.

There are also invalidations from SymJ's dependencies (OrderedCollections, DataStructures).
To fix the first three, RischIntegrate would need concrete argument types at those call
sites, for example a type assertion on the value whose `denominator` is taken. That's
optional, since the common load orders don't hit it.
