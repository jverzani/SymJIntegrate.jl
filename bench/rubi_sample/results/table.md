| System | Verified (of 2990) | Est. % of library | Unevaluated | Wrong | Unverified | Timed out | Error | Total time | Median (verified) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SymJIntegrate | 2764 (92.4%) | 93.0% | 135 | 41 | 19 | 4 | 27 | 99 min | 0.32 s |
| RischIntegrate (`Expr` terms) | 2404 (80.4%) | 79.9% | 540 | 0 | 1 | 44 | 1 | 131 min | 0.11 s |
| Giac | 1610 (53.8%) | 53.9% | 1162 | 48 | 6 | 45 | 119 | 68 min | 0.01 s |
| SymPy | 933 (31.2%) | 32.2% | 1171 | 23 | 24 | 828 | 11 | 1035 min | 0.37 s |
| RSSN | 663 (22.2%) | 22.0% | 2304 | 0 | 0 | 15 | 8 | 17 min | 0.01 s |
| Rubi's own answers (a control for the check) | 2587 (86.5%) | 86.1% | 0 | 337 | 66 | 0 | 0 | — | — |

Estimated % of the library verified, by Rubi chapter (sample size):

| Chapter | SymJIntegrate | RischIntegrate (`Expr` terms) | Giac | SymPy | RSSN | Rubi's own answers (a control for the check) |
|:---|---:|---:|---:|---:|---:|---:|
| 0 Independent test suites (101) | 98.8% | 95.9% | 85.0% | 76.6% | 70.5% | 99.5% |
| 1 Algebraic functions (1041) | 98.2% | 79.1% | 67.3% | 51.1% | 26.0% | 84.5% |
| 2 Exponentials (38) | 97.1% | 89.1% | 46.1% | 30.1% | 23.4% | 97.1% |
| 3 Logarithms (109) | 78.3% | 85.2% | 38.7% | 25.7% | 11.1% | 99.1% |
| 4 Trig functions (994) | 88.1% | 76.9% | 46.1% | 15.5% | 21.1% | 77.8% |
| 5 Inverse trig functions (161) | 95.2% | 81.9% | 36.0% | 18.9% | 6.1% | 99.3% |
| 6 Hyperbolic functions (233) | 95.6% | 85.2% | 67.8% | 21.6% | 31.6% | 93.6% |
| 7 Inverse hyperbolic functions (248) | 95.3% | 84.0% | 29.0% | 16.7% | 2.5% | 96.2% |
| 8 Special functions (65) | 67.2% | 61.9% | 23.0% | 30.5% | 5.1% | 94.4% |

Versions: SymJIntegrate: SymJ 0.1.0; SymJIntegrate 0.1.0-DEV; SymJOSR 0.1.0; RischIntegrate 1.6.0; RischIntegrate (`Expr` terms): RischIntegrate 1.6.0; Giac: Giac.jl 0.14.3; Giac 2.0.0; SymPy: SymPy 1.14.0; SymPyPythonCall 0.5.3; RSSN: RSSN 0.3.0; Rubi's own answers (a control for the check): Rubi (its answers in the test suite).
