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

include("backends.jl")
include("definite.jl")
include("glue.jl")

Base.diff(F::RischIntegrate.IntegralWithRootSums, x::SymJ.Sym) = _diff_rootsums(F, x)
isdefined(RischIntegrate, :ComplexIntegralWithRootSums) &&
    (Base.diff(F::RischIntegrate.ComplexIntegralWithRootSums, x::SymJ.Sym) = _diff_rootsums(F, x))

"""
    integrate(f, x; domain, assume, method, timeout, risch_timeout, risch_quick, check, kw...)
    integrate(f, (x, a, b), more...; assume, principal_value, drop_removable_singularities, ...)
    integrate(f)

The antiderivative of `f` in `x`, or its definite integral over `(a, b)` (several ranges:
an iterated integral, the first innermost); `integrate(f)` carries out the unevaluated
integrals (`SymJ.Integral`) in `f`.

`domain` is `:real` (the default), `:complex` or `:auto`:

* `domain = :complex`: the antiderivative is a local one in a complex variable `x`
  (`F′ = f` holomorphically), with real parameters, as RUBI's rules (SymJOSR) give it:
  `log(x)` for `1/x`, one formula for every sign of the parameters. Indefinite integrals
  only. RischIntegrate runs in its (experimental) complex mode; integrands with `abs`,
  `sign`, `conj` and the like are refused.
* `domain = :real`: integration over the reals: `x` and the parameters are taken real,
  logarithms of expressions of either sign are `log|u|` (SymJOSR's answers too), and an
  answer whose form depends on the sign of a parameter expression is returned by cases (a
  `SymJ.Cases`), as the assumptions given with `assume` (or an `@assuming` block) allow.
  `abs`, `sign`, `max`, `min` and piecewise functions are integrated piece by piece.

* `domain = :auto`: `:complex` for an indefinite integral whose integrand is holomorphic
  in `x` (no `abs`, `sign`, `conj`, `real`, `imag`, `max`, `min`, `floor`, `ceil` or
  piecewise functions), `:real` otherwise (definite integrals, `integrate(f)`, the
  integrands that complex mode refuses).

With no `domain`, `SymJIntegrate.Options`' `domain` (`:real`).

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
                   check = nothing, domain = nothing, kw...)
    o = _options(; method, timeout, risch_timeout, risch_quick, check)
    args = _sym_first(args)
    d = _domain(something(domain, o.domain), args)
    # (a budget of time per call, shared by the calls inside it; see _Budget)
    with(() -> _integrate(args...; kw..., domain = d), _OPTS => o, _BUDGET => _Budget())
end

# domain = :auto: an indefinite integral in a complex variable, as SymJOSR's rules
# (RUBI's) take it, unless the integrand is not holomorphic in x (abs, sign, conj, real,
# imag, max, min, floor, ceil, or piecewise functions), which RischIntegrate's complex mode
# refuses. Everything else over ℝ: definite integrals, integrate(f) of unevaluated
# integrals.
function _domain(d::Symbol, args)
    d in (:real, :complex, :auto) || throw(ArgumentError("integrate: domain = :$d is not :real, :complex or :auto"))
    d === :auto || return d
    (length(args) == 2 && args[1] isa Sym && args[2] isa Sym) || return :real
    _holomorphic(args[1], args[2]) ? :complex : :real
end

const _NOT_HOLOMORPHIC = (:abs, :sign, :conj, :real, :imag, :max, :min, :floor, :ceil, :piecewise, :heaviside, :dirac)
_holomorphic(f::Sym, x::Sym) = !any(in(_NOT_HOLOMORPHIC), _fns_of!(Set{Symbol}(), f, x))

_sym_first(args) = isempty(args) || !(args[1] isa Number) ? args : (Sym(args[1]), args[2:end]...)

include("specialfunctions.jl")

function __init__()
    _init_symj()
end

end
