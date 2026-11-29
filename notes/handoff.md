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

## Test status (local, Julia 1.13.4)

| | registered RischIntegrate 1.5.1 | RischIntegrate main |
|---|---|---|
| `test/backends.jl` | 27 of 27 (main) | 33 of 33 (`timeouts`) |
| SymJ's suite, `:risch` | 505 of 505, about 2.5 min | 503 of 505, 38 min |
| SymJ's suite, `:auto` | 503, 2 broken | not run to the end |

With RischIntegrate main:

- **Marked `@test_broken`:** `symj_suite.jl`, "RischIntegrate: differential
  equations", `D(x^2 * y(x) * y''(x) ~ (y(x) - x * y'(x))^2, y(x))` (half the solution
  family lost). Also "missing cases (SymPy review, round 11)",
  `integrate(x * sin(x) / (1 + cos(x)^2), (x, 0, PI)) == PI^2 / 4`, which gives −π²/4.
  Both are regressions in RischIntegrate. When it's fixed, they report an "Unexpected
  Pass": then change them back to `@test`.
- **Skipped (`@test_skip`):** "Fresnel integrals", the ∫∫ sin(x² + a²) over the disc that
  expects `RischNotImplemented`. It takes about 15 min on main (24 s on 1.5.1), which was
  36 of the 38 minutes. **Turn it back on** once RischIntegrate fixes the slowdown.
- **Not re-run after these changes:** the full suite in either mode with RischIntegrate
  main, and the `:auto` mode with the time limits. CI on the PR is the first full run.
  The 2 tests above are broken, not failing, in both modes; there may be others in `:auto`.

## Open questions and next steps, in rough order

1. **RischIntegrate's regressions**: wait for its fixes, re-enable the skipped test, and
   run the full suite. Then re-check the `:auto` numbers.
2. **Over ℝ or over ℂ** (the user's decision, deferred). SymJOSR's indefinite answers can
   be real on only part of the line: `∫ log|x² - y²| dx` is an atanh form, 2 tests marked
   `broken = osr_first`. The README lists two candidate remedies: check SymJOSR's answers
   at points of both signs, or try RischIntegrate first when the integrand has `abs` or
   parameters.
3. **Re-tune `:auto` with the limits.** `bench/policy.jl` replays SymJOSR's recorded
   comparison; it simulated a 10 s RischIntegrate limit (1,344 of 1,350 solved, 2.11 h
   against 3.76 h). A fresh run on current SymJOSR and RischIntegrate would show whether
   the rational-first rule and the 10 s default still hold. SymJOSR now solves problems
   it didn't in the recorded run.
4. **Removing SymJ's extension.** When `SymJRischIntegrateExt` leaves SymJ, delete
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
