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
  - `[sources]`: SymJ and SymJOSR from GitHub `main`. RischIntegrate is from the
    registry, compat "1.6" (2026-12-03; 1.6.0 has #223).
- **The notes in `notes/`** were passed to the other packages:
  - `risch-handoff-timeout.md` and `osr-handoff-timeout.md`: done (#223, #39).
  - `risch-handoff-main-regressions.md`: **open**. RischIntegrate main since 1.5.1 has 3
    regressions; the RischIntegrate side is looking into them.

## Test status (local, Julia 1.13.4, 2026-12-03)

With RischIntegrate main at 5dbf65f (after #226), SymJOSR main and SymJ main:

| | Result |
|---|---|
| `test/backends.jl` | 47 of 47 |
| SymJ's suite, `:risch` | 505, 2 broken |
| SymJ's suite, `:auto` | 505, 2 broken |

The 2 broken tests are SymJOSR's over-ℂ form of ∫ log|x² − y²| dx, tested explicitly
with `method = :osr` (below). RischIntegrate's three regressions since 1.5.1 are all
fixed (`notes/risch-handoff-main-regressions.md`).

## Open questions and next steps, in rough order

1. **Done (2026-12-03):** RischIntegrate 1.6.0 is tagged and used from the registry;
   SymJ's extension is removed (SymJ #262, this package's #8 and #10).
2. **Over ℝ or over ℂ** (the user's decision, deferred). SymJOSR's indefinite answers can
   be real on only part of the line: `∫ log|x² - y²| dx` is an atanh form, 2 tests marked
   `broken = osr_first`. And they have no cases on parameter signs: with SymJOSR first,
   `∫ 1/(a + b cos x)^2 dx` is a generic formula where RischIntegrate gives cases. Two
   candidate remedies: check SymJOSR's answers at points of both signs and outside the unit
   interval, or try RischIntegrate first when the integrand has `abs` or parameters.
3. **Precompile workloads** (`notes/compile-flags.md`): compilation counts toward the time
   limits, so a session's first integrals can time out where later ones would not. The
   note lists the routes that compile most. They are spread across many families of
   integrands, and could go in RischIntegrate's workload (on `Expr`) or this package's
   (on `Sym`). SymJOSR has no workload; one would need the rules at precompile time.
   (`:auto` was re-tuned on 2026-12-02, see `notes/auto-tuning-2026-12-02.md`: the same order, SymJOSR's limit
   10 → 30 s, and the limits now bound a whole `integrate` call. Then a quick try of
   RischIntegrate first on non-rational integrands was added: compilation in a fresh
   session often uses up its 0.5 s, so a workload would make it work from the first call. Re-run
   `bench/driver.py` after large changes in either backend.)
4. **Removing SymJ's extension.** The user's goal. `bench/apostol_compare.jl` checks it: on
   the 175 Apostol problems SymJIntegrate verifies all, with `:auto` as fast as the
   extension (2.0 s against 1.8 s compiled) since the quick try of RischIntegrate
   (`risch_quick`, 2026-12-02; the user chose faster easy problems over a little time on
   hard ones: `notes/auto-tuning-2026-12-02.md`). When `SymJRischIntegrateExt` leaves SymJ, delete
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
