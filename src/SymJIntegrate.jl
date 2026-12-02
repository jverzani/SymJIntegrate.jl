"""
    SymJIntegrate

Symbolic integration for [SymJ](https://github.com/jverzani/SymJ.jl), from two backends:

* [RischIntegrate](https://github.com/jverzani/RischIntegrate.jl), the Risch algorithm
  with extensions for special functions;
* [SymJOSR](https://github.com/jverzani/SymJOSR.jl), RUBI's integration rules from
  OpenSymbolicRules.

```julia
using SymJ, SymJIntegrate
@syms x a
integrate(x * sin(x), x)
integrate(1 / (x^2 + a), x)              # by cases on the sign of a
integrate(exp(-x^2), (x, -Inf, Inf))     # definite
integrate(sin(x)^3, x; method = :risch)  # one backend only
```

See [`integrate`](@ref) and [`SymJIntegrate.Options`](@ref) for how the backends are
combined.
"""
module SymJIntegrate

using SymJ
using SymJ: Sym, subs, N
using Base.ScopedValues: ScopedValue, with
import RischIntegrate
import SymJOSR
using PrecompileTools: @setup_workload, @compile_workload

export integrate

# SymJ's own RischIntegrate extension, loaded with RischIntegrate, defines some of the
# methods glue.jl and specialfunctions.jl define; while it exists those are left to it.
# (Remove once SymJ drops the extension.)
const _SYMJ_RISCH_EXT = Base.get_extension(SymJ, :SymJRischIntegrateExt) !== nothing

include("backends.jl")
include("glue.jl")

_SYMJ_RISCH_EXT || (Base.diff(F::RischIntegrate.IntegralWithRootSums, x::SymJ.Sym) = _diff_rootsums(F, x))

"""
    integrate(f, x; assume, method, timeout, risch_timeout, risch_quick, check, kw...)
    integrate(f, (x, a, b), more...; assume, principal_value, drop_removable_singularities, ...)
    integrate(f)

The antiderivative of `f` in `x`, or its definite integral over `(a, b)` (several ranges:
an iterated integral, the first innermost); `integrate(f)` carries out the unevaluated
integrals (`SymJ.Integral`) in `f`.

Integration is over the reals: `x` and the parameters are taken real, logarithms of
expressions of either sign are `log|u|`, and an answer whose form depends on the sign of a
parameter expression is returned by cases (a `SymJ.Cases`), as the assumptions given with
`assume` (or an `@assuming` block) allow.

Keywords for the backends (see [`SymJIntegrate.Options`](@ref)):

* `method = :auto`: which backends, in which order (`:risch`, `:osr`, `:risch_osr`,
  `:osr_risch`, `:shortest`);
* `timeout = 30.0`: seconds for SymJOSR;
* `risch_timeout = nothing`: seconds for RischIntegrate (by default 10 s when it is the
  fallback, no limit when it goes first);
  as the fallback it may run out of time before proving non-elementarity, giving
  `RischIntegrate.TimedOut` in place of `NotElementary`;
* `risch_quick = 0.5`: with `:auto`, seconds of a first try of RischIntegrate on an
  integrand that is not rational, before SymJOSR (0: SymJOSR first);
* `check = true`: verify SymJOSR's answers numerically.

Other keywords are passed to RischIntegrate's `risch_integrate`.

With no answer from any backend, RischIntegrate's exception is thrown: `NotElementary`
when there is provably no elementary antiderivative.
"""
function integrate(args...; method = nothing, timeout = nothing, risch_timeout = nothing, risch_quick = nothing,
                   check = nothing, kw...)
    o = _options(; method, timeout, risch_timeout, risch_quick, check)
    a = _sym_first(args)
    # (a budget of time per call, shared by the calls inside it; see _Budget)
    b = _Budget()
    r = with(() -> _integrate(a...; kw...), _OPTS => o, _BUDGET => b)
    # an answer by cases from :auto's quick try of RischIntegrate: SymJOSR first instead,
    # for its generic answer (see _plain); in the same budget
    if r isa SymJ.Cases && b.quick && o.method === :auto
        o0 = Options(; method = o.method, timeout = o.timeout, risch_timeout = o.risch_timeout, risch_quick = 0.0,
                     check = o.check, after_not_elementary = o.after_not_elementary)
        r = with(() -> _integrate(a...; kw...), _OPTS => o0, _BUDGET => b)
    end
    r
end

_sym_first(args) = isempty(args) || !(args[1] isa Number) ? args : (Sym(args[1]), args[2:end]...)

include("specialfunctions.jl")

function __init__()
    _init_symj()
end

end
