# Integration on a stratified sample of Rubi's test suite

This compares SymJIntegrate, RischIntegrate, Giac, SymPy and RSSN on 2990 problems drawn
from Rubi's integration test suite (about 72,000 problems). Each answer is checked the same
way, and the counts are weighted to estimate each system's share of the whole library. It
replaces RischIntegrate's README table on the 1680 problems collected by
SymbolicIntegration.jl.

## Results (2026-12-04)

| System | Verified (of 2990) | Est. % of library | Unevaluated | Wrong | Unverified | Timed out | Error | Total time | Median (verified) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SymJIntegrate | 2764 (92.4%) | 93.0% | 135 | 41 | 19 | 4 | 27 | 99 min | 0.32 s |
| RischIntegrate (`Expr` terms) | 2404 (80.4%) | 79.9% | 540 | 0 | 1 | 44 | 1 | 131 min | 0.11 s |
| Giac | 1610 (53.8%) | 53.9% | 1162 | 48 | 6 | 45 | 119 | 68 min | 0.01 s |
| SymPy | 933 (31.2%) | 32.2% | 1171 | 23 | 24 | 828 | 11 | 1035 min | 0.37 s |
| RSSN | 663 (22.2%) | 22.0% | 2304 | 0 | 0 | 15 | 8 | 17 min | 0.01 s |
| Rubi's own answers (a control for the check) | 2587 (86.5%) | 86.1% | 0 | 337 | 66 | 0 | 0 | — | — |

- **Versions:**
  - SymJIntegrate at c825250 (`main`), with SymJ `main` fd46359 and SymJOSR `main` d77ef9b;
  - RischIntegrate 1.6.0, Giac 2.0.0 (Giac.jl 0.14.3), SymPy 1.14.0 (SymPyPythonCall 0.5.3), RSSN 0.3.0;
  - Julia 1.13.4, Apple silicon.
- **Run conditions:** 60 s a problem, 4 workers per system, the systems one after
  another. The load average from other work was 2–5. Times are the integrate calls only,
  compilation included; a time-out counts as 60 s.
- **The control row:** Rubi's own answers through the same check. It shows how often the
  check itself fails a correct answer (see below).
- **By chapter:** `results/table.md` also has the estimate for each Rubi chapter.

## The sample

`sample.tsv` has one problem per line: sample index, weight, Rubi file, line, variable,
integrand (Julia syntax, Rubi's function names: `Ei`, `FresnelS`, `LambertW`, ...).

It is RischIntegrate's scan sample (`~/julia/RischIntegrate-scans/scan120`), drawn as
`make_sample.jl` describes:
- **Library:** Rubi's test suite, from the Maple-syntax files at
  https://rulebasedintegration.org (`MapleSyntaxTestFiles.zip`), 72,819 problems. Problems
  with abstract functions (`f(x)`, `Pq(x)`) are left out.
- **Pool:** the 69,144 problems Rubi itself integrates.
- **Strata:** the 182 sections of Rubi's tree (three levels of the file path), each
  with max(5, its proportional share of 3000) problems, drawn with seed 120.
- **Weights:** a problem's weight is its section's size over its sample size. The
  "est. %" column is the weighted share verified, an estimate for the whole library.

`julia make_sample.jl problems72k.jls sample.tsv` redraws it. The library isn't in this
repository (44 MB); it's `rubi72k/problems72k.jls` in the scans folder, built by
`rubi72k/convert.jl` from the zip.

## The check (`check.jl`)

This is the same check as RischIntegrate's scans (`rubi72k/worker72k_eh.jl`):
- **Points:** F′ = f by central differences at x = 0.31 and 0.57, with parameters
  1.13, 2.13, … in alphabetical order.
- **Real points:** if that doesn't verify, at the first two points where the integrand
  is real.
- **Rechecking a "wrong":**
  - at points where every real radicand is positive;
  - in 256-bit arithmetic.
- **Outcomes:** `verified`, `wrong`, or `unverified` (the answer couldn't be evaluated).

Answers are read as Julia `Expr`s and evaluated in the module `RubiCheck`. That module
defines Rubi's special functions numerically, and each adapter adds the names its system
uses: SymJ's `li2`, Giac's `dilog`, SymPy's `hyper`, RSSN's `ei`. Additions over the scans'
check:
- the elliptic integrals `EllipticF`, `EllipticE` and `EllipticPi`, in Mathematica's
  convention, by Carlson's forms;
- a negative literal raised to a fractional power, as in `(-1)^(2/3)`, evaluated as a
  complex number (the principal branch), where Julia's real power is a `DomainError`.

### A control: Rubi's own answers

`rubi_control.jl` runs the check on Rubi's own answers to the 2990 problems, which its
authors verified in Mathematica. 2587 of them verify (86.5%), 337 count as wrong and 66
can't be evaluated. That's the check's miss rate, and it applies to every system's
answers:
- answers in Rubi's style are written over ℂ, and at the real points the check uses some
  of their branches differ from the integrand's;
- some can't be evaluated numerically, for example AppellF1 or hypergeometric functions
  outside their series' disc.

Of SymJIntegrate's 41 answers counted wrong, 37 are problems where Rubi's own answer counts
as wrong too. Most come from SymJOSR's Rubi rules, in elliptic-integral or ₂F₁ forms.
Answers written for the real line, like RischIntegrate's, pass the check more often than
Rubi's. That's how a system can verify more problems than the control does.

## The systems (`sys_*.jl`, `env_*`)

Each adapter turns the integrand into the system's terms, calls its integrator (only that
call is timed), and reads the answer back as an `Expr`.

| Adapter | System | Integration | Parameters |
|:---|:---|:---|:---|
| `sys_symj.jl` | SymJ + SymJIntegrate (`env_symj`: this package by path, SymJ and SymJOSR from GitHub `main`) | `integrate(f, x; assume)`, default `method = :auto` | assumed positive; an answer by cases is read at the case that holds at the check's values |
| `sys_risch.jl` | RischIntegrate on `Expr` (registry) | `risch_integrate(f, x; build, lift)`, as the scans | none |
| `sys_giac.jl` | Giac (Giac.jl) | `integrate(f, x)`, as text | `assume(p > 0)` |
| `sys_sympy.jl` | SymPy (SymPyPythonCall) | `integrate(f, x)`; answers through `julia_code` | `positive = True` |
| `sys_rssn.jl` | RSSN 0.3.0 (Julia bindings from the release archive) | `integral(f, x)`, as text | none (no assumptions) |

Giac, SymPy and RSSN get their parameters renamed `p_a`, `p_b`, … and back, because
their `e`, `E`, `I`, `i` and similar names are built-in constants.

How each outcome is counted:
- **Unevaluated:** the system had no answer. That's an integral left unevaluated, even
  partly, `NotElementary`, a refusal, SymJIntegrate's own time limits, or an integrand the
  adapter can't express in the system (for example `FresnelS` for Giac).
- **Timed out:** over the 60 s limit. The worker is then killed and restarted (`supervise.jl`).
- **Error:** an exception from the system, or a crash.

RSSN isn't registered. Unpack v0.3.0 next to this repository's folder (`env_rssn` points
at `../../../../RSSN`):
```sh
gh release download v0.3.0 -R Apich-Organization/rssn -p 'rssn-0.3.0-macos-aarch64-julia.tar.gz'
tar -xzf rssn-0.3.0-macos-aarch64-julia.tar.gz -C ~/julia
```

## Running it

```sh
cd bench/rubi_sample
for e in env_*; do julia +1.13.4 --project=$e -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'; done
./run.sh 60 risch symj giac rssn sympy      # 4 workers per system, systems one after another
julia tally.jl > results/table.md
```

- **`run.sh`:** writes `results/SYSTEM_k.tsv`, one line per problem: status, seconds,
  answer. The first line of each file gives the versions used.
- **The raw results** of the run above are in `results/results-2026-12-04.tar.gz`. Unpack
  them into `results/` (`tar xzf results/results-2026-12-04.tar.gz -C results`) before
  tallying or rechecking.
- **Updating:** rerun only the systems that changed, for example `./run.sh 60 symj`,
  then tally again.
- **After changing the check** or an adapter's numerical definitions: run
  `julia +1.13.4 --project=env_SYSTEM recheck.jl SYSTEM ['REGEX']`. It checks the stored
  answers marked wrong or unverified again, and with REGEX also the verified ones that
  match it.
- **The control:** `julia +1.13.4 --project=env_symj rubi_control.jl .../scan120/sample.jls results/rubi_1.tsv`
  needs Rubi's answers, which are in the scans' `sample.jls`, not in `sample.tsv`.
- **Single problems:** to try a few, run
  `julia +1.13.4 --project=env_symj worker.jl symj START STOP STEP OUT.tsv`.
- **Julia version:** use `julia +1.13.4` throughout. Every 1.13.x shares
  `~/.julia/compiled/v1.13`, so mixing versions makes each session recompile.
- **Timing:** run on a quiet machine. Times include each system's compilation on its first
  problems; `run.log` records the load average when each system starts.
