# SymJIntegrate handoff — 2026-11-29

The state of the package after the first session, and what's next. Read README.md first
for the design: how the backends are combined, and why.

## Where things stand

- **main** (`05e87df`): the package, glue code moved from SymJ's `SymJRischIntegrateExt`,
  the `:auto` strategy, and CI and spell check as in SymJ.
- **branch `timeouts`**, open as a PR: the time limits.
  - `_osr` uses `SymJOSR.integrate(...; timeout)` (SymJOSR #39, merged). With an older
    SymJOSR it falls back to `_osr_deadline`, which sets the session-wide `_DEADLINE`.
    Remove the fallback once a release with #39 is required.
  - `risch_timeout` uses `risch_integrate(...; timeout)` (RischIntegrate #223, merged,
    not yet released). By default there is no limit when RischIntegrate goes first and
    `RISCH_FALLBACK_TIMEOUT[] = 10.0` when it is the fallback. The keyword is detected on
    `risch_integrate`, not `integrate`, which forwards `kw...`.
  - `[sources]`: SymJ, SymJOSR and RischIntegrate from GitHub `main`. RischIntegrate is
    from `main` because #223 isn't released. Go back to the registry, with compat
    "1.6" or whatever release has #223, once it is.
- **The notes in `notes/`** were passed to the other packages:
  - `risch-handoff-timeout.md` and `osr-handoff-timeout.md`: done (#223, #39).
  - `risch-handoff-main-regressions.md`: **open**. RischIntegrate main since 1.5.1 has 3
    regressions; the RischIntegrate side is looking into them.

## Test status (local, Julia 1.13.4, 2026-12-02)

With RischIntegrate main after #224 and #225, SymJOSR main and SymJ main:

| | Result |
|---|---|
| `test/backends.jl` | 34 of 34 |
| SymJ's suite, `:risch` | 505, 1 broken, 5.6 min |
| SymJ's suite, `:auto` | 503, 3 broken, 3.5 min |

The broken tests:

- **Both modes:** "missing cases (SymPy review, round 11)",
  `integrate(x * sin(x) / (1 + cos(x)^2), (x, 0, PI))` is a float equal to π²/4, not
  `PI^2 / 4`. That's inexact since RischIntegrate #224, which fixed its sign. The numeric
  check passes, the exact one is `@test_broken`. See
  `notes/risch-handoff-main-regressions.md`, status section.
- **`:auto` only:** the 2 over-ℝ tests (below).

RischIntegrate's other two regressions are fixed: the dsolve test passes again, and the
double integral over the disc runs again (49 s, was 15 min).

## Open questions and next steps, in rough order

1. **The inexact definite integral** (RischIntegrate #224): when RischIntegrate has a fix,
   the `@test_broken` reports an "Unexpected Pass"; change it back to `@test`.
2. **Over ℝ or over ℂ** (the user's decision, deferred). SymJOSR's indefinite answers can
   be real on only part of the line: `∫ log|x² - y²| dx` is an atanh form, 2 tests marked
   `broken = osr_first`. The README lists two candidate remedies: check SymJOSR's answers
   at points of both signs, or try RischIntegrate first when the integrand has `abs` or
   parameters.
3. **Precompile workloads** (`notes/compile-flags.md`): compilation counts toward the time
   limits, so a session's first integrals can time out where later ones would not. The
   note lists the routes that compile most. They are spread across many families of
   integrands, and could go in RischIntegrate's workload (on `Expr`) or this package's
   (on `Sym`). SymJOSR has no workload; one would need the rules at precompile time.
   (`:auto` was re-tuned on 2026-12-02, see the README: the same order, SymJOSR's limit
   10 → 30 s, and the limits now bound a whole `integrate` call. Then a quick try of
   RischIntegrate first on non-rational integrands was added: compilation in a fresh
   session often uses up its 0.5 s, so a workload would make it work from the first call. Re-run
   `bench/driver.py` after large changes in either backend.)
4. **Removing SymJ's extension.** The user's goal. `bench/apostol_compare.jl` checks it: on
   the 175 Apostol problems SymJIntegrate verifies all, with `:auto` as fast as the
   extension (2.0 s against 1.8 s compiled) since the quick try of RischIntegrate
   (`risch_quick`, 2026-12-02; the user chose faster easy problems over a little time on
   hard ones: README, "The quick try"). When `SymJRischIntegrateExt` leaves SymJ, delete
   `_SYMJ_RISCH_EXT` and the guards on it (`src/SymJIntegrate.jl`,
   `src/specialfunctions.jl`). SymJ's own tests that integrate would then need
   SymJIntegrate as a test dependency.
5. **Smaller things:**
   - `log(abs(x^2))` in SymJOSR answers, where `log|x|` was meant (`_log_abs` on its
     `log(x^2)`);
   - the first SymJOSR call of a session takes about 9 s (loading the rules);
   - the docs build hasn't been tried.

## Running things

```bash
julia --project=. test/runtests.jl                         # everything (~10 min on 1.5.1)
SYMJINTEGRATE_SUITE=none julia --project=. test/runtests.jl   # backends only (~1 min)
SYMJINTEGRATE_SUITE=risch|auto julia --project=. test/runtests.jl
julia --project=. bench/policy.jl ~/julia/SymJOSR.jl/notes/risch-comparison/results.tsv
```

`SymJIntegrate.LAST_BACKEND[]` says which backend gave the last answer (`:risch`, `:osr`,
`:osr_unverified`).
