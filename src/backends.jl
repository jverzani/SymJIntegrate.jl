# The two integrators and how they are combined.
#
# Everything SymJ does before and after integrating (assumptions, piecewise functions,
# unknown functions, the signs of parameters, definite integrals) is in glue.jl and calls
# `_core(f, x; kw...)` for an antiderivative of a plain integrand. `_core` picks the order
# in which the backends are tried, by `method` and a classification of `f`.
#
#   RischIntegrate: a decision procedure for elementary integrals, with extensions for
#     special functions. It takes the assumptions (a sign oracle), so SymJ gets answers by
#     cases on the signs of parameters (∫ 1/(x² + a) dx: atan for a > 0, log for a < 0).
#     It proves non-elementarity (`NotElementary`), which the definite-integral code uses.
#     A time limit (its `timeout`, RischIntegrate #223) is used when it is the fallback.
#   SymJOSR: RUBI's rules. Broader coverage on RUBI's test suite and usually smaller
#     answers (trig, hyperbolic, inverse functions), but the answers are generic, over ℂ,
#     with no cases, and are not verified by construction. It has a time limit.

"""
    SymJIntegrate.Options(; method = :auto, timeout = 30.0, risch_timeout = nothing, risch_quick = 0.5, check = true, domain = :real)

How [`integrate`](@ref) uses its backends; each is also a keyword of `integrate`.

* `method`:
  * `:auto` (the default): RischIntegrate first, with no limit, for rational integrands
    (see [`risch_first`](@ref)), SymJOSR as the fallback. Otherwise a quick try of
    RischIntegrate (`risch_quick` seconds), then SymJOSR, then RischIntegrate again (its
    fallback limit) if the quick try ran out of time or its answer wasn't taken: only a
    plain answer is (see `_plain`), not one by cases, with root sums, or complex.
  * `:risch`, `:osr`: that backend only.
  * `:risch_osr`, `:osr_risch`: both, in that order.
  * `:shortest`: both; the answer with the smaller leaf count.
* `timeout`: seconds for SymJOSR (30: in bench/policy.jl's replay, 10 lost 22 of 1,393
  solved problems, a third of them to compilation in a session's first calls).
* `risch_timeout`: seconds for RischIntegrate. `nothing` (the default): no limit when it
  is tried first (rational integrands, definite integrals, `dsolve`, `method = :risch`),
  `SymJIntegrate.RISCH_FALLBACK_TIMEOUT[]` (10 s) when it is the fallback after SymJOSR.
  The limit is per antiderivative, can be overrun by one step RischIntegrate cannot
  divide (rarely more than a few seconds), and counts compilation: the first calls of a
  session are slower. Used only with a RischIntegrate that takes it (#223).
  As the fallback, it can run out of time before it proves there is no elementary
  antiderivative: `TimedOut` then comes in place of `NotElementary`. Pass
  `risch_timeout = Inf` for the proof.
* `risch_quick`: seconds of `:auto`'s first try of RischIntegrate on an integrand that is
  not rational (0.5; 0: SymJOSR first, as before 2026-12). RischIntegrate is much faster
  than SymJOSR on what it solves quickly (the Apostol problems: 1.2 s against 4.9 s for
  175), and its slow failures are cut short. On the RUBI sample: the same coverage, 2%
  more time, 3% larger answers (README). Counted in RischIntegrate's budget.
* Both limits bound a whole `integrate` call: the time a backend spends on all of the
  call's parts (cases on parameter signs, pieces, the antiderivatives of an iterated
  integral) together.
* `check`: check SymJOSR's answers by differentiating at random points; one that fails is
  kept only if no other backend gives an answer.
* `domain`: `:real`, `:complex` or `:auto`, when the caller gives none (`:real`). See
  [`integrate`](@ref).
"""
Base.@kwdef struct Options
    method::Symbol = :auto
    timeout::Float64 = 30.0
    risch_timeout::Union{Nothing,Float64} = nothing
    risch_quick::Float64 = 0.5
    check::Bool = true
    # try SymJOSR after RischIntegrate proved there is no elementary antiderivative?
    after_not_elementary::Bool = true
    # the domain when the caller gives none (:real, :complex, :auto; see _domain)
    domain::Symbol = :real
end

const METHODS = (:auto, :risch, :osr, :risch_osr, :osr_risch, :shortest)
const _OPTS = ScopedValue(Options())

# the options of an outer call, with those given here changed (nested integrate calls in
# glue.jl, which pass no options, keep the outer call's)
function _options(; method = nothing, timeout = nothing, risch_timeout = nothing, risch_quick = nothing, check = nothing)
    o = _OPTS[]
    m = something(method, o.method)
    m in METHODS || throw(ArgumentError("integrate: method = :$m is not one of $(join(METHODS, ", "))"))
    rt = risch_timeout === nothing ? o.risch_timeout : Float64(risch_timeout)
    Options(; method = m, timeout = Float64(something(timeout, o.timeout)), risch_timeout = rt,
            risch_quick = Float64(something(risch_quick, o.risch_quick)),
            check = something(check, o.check), after_not_elementary = o.after_not_elementary,
            domain = o.domain)
end

# ---- the backends ------------------------------------------------------------------

# RischIntegrate: its answer (a Sym or an IntegralWithRootSums), or its exception
# (RischIntegrate.TimedOut past a finite `limit`, with a RischIntegrate that takes one)
function _risch(f::Sym, x::Sym, limit::Float64; kw...)
    # (domain = :complex: SymJ's im, (-1)^(1/2), is a radical its complex mode refuses; the
    # symbol im is its imaginary unit, as in an Expr)
    if get(kw, :domain, nothing) === :complex && SymJ._has_imag_unit(f)
        I = Sym(:im)
        F = _risch(subs(f, SymJ.IM => I), x, limit; kw...)
        return F isa Sym ? subs(F, I => SymJ.IM) : F
    end
    isfinite(limit) && _risch_has_timeout() && return RischIntegrate.risch_integrate(f, x; timeout = limit, kw...)
    RischIntegrate.risch_integrate(f, x; kw...)
end

const RISCH_FALLBACK_TIMEOUT = Ref(10.0)

# does risch_integrate take a timeout (RischIntegrate #223)? (integrate forwards kw..., so
# its methods do not show it)
const _RISCH_TIMEOUT = Ref{Union{Nothing,Bool}}(nothing)
function _risch_has_timeout()
    _RISCH_TIMEOUT[] === nothing && (_RISCH_TIMEOUT[] = any(m -> :timeout in Base.kwarg_decl(m), methods(RischIntegrate.risch_integrate)))
    _RISCH_TIMEOUT[]::Bool
end

# the limit for RischIntegrate, tried `first` or not
_risch_limit(o::Options, first::Bool) = something(o.risch_timeout, first ? Inf : RISCH_FALLBACK_TIMEOUT[])

# SymJOSR: an answer (a Sym) or nothing (no rule applied, a cycle, or out of time)
function _osr(f::Sym, x::Sym, timeout::Float64)
    R = SymJOSR.load_rules()
    try
        # (its timeout keyword, SymJOSR #39: nothing when out of time, and a deadline per
        # call, task-safe)
        _osr_has_timeout() && return SymJOSR.integrate(f, x; rules = R, timeout)
        _osr_deadline(f, x, R, timeout)
    catch err
        err isa InterruptException && rethrow()
        # (a rule's right side that errors is a rule gap, not an answer)
        nothing
    end
end

# does SymJOSR.integrate take a timeout (SymJOSR #39)?
const _OSR_TIMEOUT = Ref{Union{Nothing,Bool}}(nothing)
function _osr_has_timeout()
    _OSR_TIMEOUT[] === nothing && (_OSR_TIMEOUT[] = any(m -> :timeout in Base.kwarg_decl(m), methods(SymJOSR.integrate)))
    _OSR_TIMEOUT[]::Bool
end

# a SymJOSR from before #39: its session-wide deadline, set and restored here (not
# task-safe). Remove once SymJIntegrate requires a SymJOSR with the keyword.
function _osr_deadline(f::Sym, x::Sym, R, timeout::Float64)
    old = SymJOSR._DEADLINE[]
    SymJOSR._DEADLINE[] = min(old, time() + timeout)
    try
        SymJOSR.integrate(f, x; rules = R)
    catch err
        err isa SymJOSR.TimedOut && return nothing
        rethrow()
    finally
        SymJOSR._DEADLINE[] = old
    end
end

# does F' = f, by SymJOSR's check (random points, exact where it can)?
function _verified(F::Sym, f::Sym, x::Sym)
    X = SymJOSR.X
    try
        SymJOSR._verify(subs(F, x => X), subs(f, x => X))
    catch err
        err isa InterruptException && rethrow()
        false
    end
end

leafcount(F::Sym) = SymJOSR.leafcount(F)
leafcount(F) = typemax(Int)            # an IntegralWithRootSums, a Cases: not comparable

# ---- classification ----------------------------------------------------------------

const _TRIG_HYP = (:sin, :cos, :tan, :cot, :sec, :csc, :sinh, :cosh, :tanh, :coth, :sech, :csch,
                   :asin, :acos, :atan, :acot, :asec, :acsc, :asinh, :acosh, :atanh, :acoth, :asech, :acsch)

# the names of the functions applied in e to expressions in x
function _fns_of!(out::Set{Symbol}, e::Sym, x::Sym)
    e.kind == SymJ.FN && SymJ.has(e, x) && push!(out, e.name)
    foreach(a -> _fns_of!(out, a, x), e.args)
    foreach(a -> _fns_of!(out, a, x), e.exps)
    out
end

# is f a rational function of x (its parameters anything free of x)?
function _isrational(f::Sym, x::Sym)
    SymJ.has(f, x) || return true
    f.kind == SymJ.SYMBOL && return true
    f.kind == SymJ.FN && return false
    if f.kind == SymJ.POW
        b, e = f.args
        return !SymJ.has(e, x) && _isintexp(e) && _isrational(b, x)
    end
    if f.kind == SymJ.MUL
        return all(((b, e),) -> (!SymJ.has(b, x) && !SymJ.has(e, x)) || (!SymJ.has(e, x) && _isintexp(e) && _isrational(b, x)), zip(f.args, f.exps))
    end
    f.kind == SymJ.ADD && return all(a -> _isrational(a, x), f.args)
    false
end

"""
    risch_first(f, x) -> Bool

Whether `method = :auto` tries RischIntegrate before SymJOSR, with no limit, for the
integrand `f`: when `f` is a rational function of `x` (its parameters anything free of
`x`). (Other integrands get a quick try of RischIntegrate first: `risch_quick`.) There
RischIntegrate's algorithm is complete, slightly faster than SymJOSR, its answers are as
short, and it gives answers by cases on the signs of parameters (atan or log), as SymJ's
integration over ℝ wants. Otherwise SymJOSR goes first: it covers more, is faster, and
fails fast, where RischIntegrate's failures are slow (its timeouts).

(From the 1,693 problems of SymJOSR's `notes/risch-comparison`, replayed by
`bench/policy.jl`: SymJOSR first solves the same 1,350 problems as RischIntegrate first in
half the time; small non-rational integrands were no faster in RischIntegrate.)
"""
risch_first(f::Sym, x::Sym) = _isrational(f, x)

function _order(o::Options, f::Sym, x::Sym)
    m = o.method
    m === :risch && return (:risch,)
    m === :osr && return (:osr,)
    m === :risch_osr && return (:risch, :osr)
    m === :osr_risch && return (:osr, :risch)
    m === :shortest && return (:risch, :osr)
    risch_first(f, x) && return (:risch, :osr)
    # (a quick first try of RischIntegrate, then SymJOSR, then RischIntegrate again if the
    # quick try ran out of time; with a RischIntegrate that takes a time limit)
    o.risch_quick > 0 && _risch_has_timeout() && return (:risch_quick, :osr, :risch)
    (:osr, :risch)
end

# ---- the combination ---------------------------------------------------------------

# the backend that gave the last answer of _core, for tests and benchmarks
const LAST_BACKEND = Ref{Symbol}(:none)

"""
    _core(f, x; kw...)

An antiderivative of `f` in `x` from the backends, in the order of the current options;
`kw` are RischIntegrate's (`sign`, the sign oracle, ...). The first answer is taken, except
that a SymJOSR answer that fails verification is held back while another backend is tried,
and with `method = :shortest` both are run. With no answer, RischIntegrate's exception is
thrown (`NotElementary` when it proved there is no elementary antiderivative, which the
definite-integral code relies on), else an `ArgumentError`.
"""
function _core(f::Sym, x::Sym; kw...)
    o = _OPTS[]
    bud = something(_BUDGET[], _Budget())
    err = nothing                  # RischIntegrate's exception
    held = nothing                 # an unverified SymJOSR answer
    found = Any[]                  # (backend, answer) with :shortest
    quick = false                  # a quick try of RischIntegrate made
    gated = false                  # its answer not taken (not plain: see _plain)
    for (i, b) in enumerate(_order(o, f, x))
        r = if b === :risch && quick && !(gated || _istimedout(err))
            nothing                # (the quick try ended otherwise: a proof, or a refusal)
        elseif b === :risch || b === :risch_quick
            if b === :risch_quick
                quick = true
                rl = _risch_limit(o, false)
                lim = min(o.risch_quick, isfinite(rl) ? rl : Inf)
                left = min(o.risch_quick, isfinite(rl) ? rl - bud.risch : Inf)
            else
                lim = _risch_limit(o, i == 1)
                left = isfinite(lim) ? lim - bud.risch : Inf
            end
            t0 = time()
            try
                # (its budget for this integrate call spent: out of time, without a call)
                left > 0 || throw(_timed_out(lim))
                if b === :risch_quick
                    # (a sign the assumptions leave open: noted, and not recorded for cases)
                    asked = Ref(false)
                    kq = haskey(kw, :sign) ?
                        (; kw..., sign = p -> (s = kw[:sign](p); s === nothing && (asked[] = true); s)) : kw
                    F = with(() -> _risch(f, x, left; kq...), _QUICK => true)
                    _plain(F, f, asked[]) ? F : (gated = true; nothing)
                else
                    _risch(f, x, left; kw...)
                end
            catch e
                e isa InterruptException && rethrow()
                # (out of time: reported with the call's limit, not the part of it left)
                err = isfinite(lim) && isdefined(RischIntegrate, :TimedOut) && e isa RischIntegrate.TimedOut ? _timed_out(lim) : e
                nothing
            finally
                bud.risch += time() - t0
            end
        elseif err isa RischIntegrate.NotElementary && !o.after_not_elementary
            nothing
        else
            left = o.timeout - bud.osr
            t0 = time()
            F = left > 0 ? _osr(f, x, left) : nothing
            bud.osr += time() - t0
            if F !== nothing && o.check && !_verified(F, f, x)
                held === nothing && (held = F)
                F = nothing
            end
            F
        end
        r === nothing && continue
        o.method === :shortest || (LAST_BACKEND[] = b; return r)
        push!(found, (b, r))
    end
    if !isempty(found)
        b, r = argmin(p -> leafcount(p[2]), found)
        LAST_BACKEND[] = b
        return r
    end
    if held !== nothing
        LAST_BACKEND[] = :osr_unverified
        return held
    end
    LAST_BACKEND[] = :none
    err === nothing || throw(err)
    throw(ArgumentError("integrate: no antiderivative found for $f in $x"))
end

_isintexp(e::Sym) = e.kind == SymJ.NUMBER && SymJ.isexact(e.num) && SymJ._isint(e.num)

# the options for definite integrals and dsolve: with method = :auto, RischIntegrate first
# for every integrand, SymJOSR as the fallback except after NotElementary (the definite
# integral then has its own ways: an unevaluated integral, differentiation under the
# integral sign; SymJOSR's special-function answers, gamma(1/3, -x^3), defeat its limits)
_risch_first_options(o::Options) = o.method === :auto ?
    Options(; method = :risch_osr, timeout = o.timeout, risch_timeout = o.risch_timeout, risch_quick = o.risch_quick,
            check = o.check, after_not_elementary = false, domain = o.domain) : o

# The time each backend has spent in the current integrate call. The limits (timeout,
# risch_timeout) bound a whole call, not each backend call in it: answers by cases on the
# signs of parameters call a backend once per case, pieces once per piece, and iterated
# integrals once per antiderivative. (Before, each call had the full limit, and an integral
# by cases took 46 s under a 30 s limit.)
mutable struct _Budget
    risch::Float64
    osr::Float64
end
_Budget() = _Budget(0.0, 0.0)
# (nothing outside an integrate call: each backend call its own budget then)
const _BUDGET = ScopedValue{Union{Nothing,_Budget}}(nothing)

# Is the quick try's answer F to f taken: a single expression (no root sums), with no sign
# of a parameter left open (asked: RischIntegrate asked one the assumptions don't decide;
# its answer would come by cases), and no i unless f has one? Otherwise SymJOSR's answer
# is preferred: generic, real, checked. (2026-12-02, the RUBI sample: with this gate, the
# same 1,370 verified as SymJOSR first in 2% more time; without it, 47 fewer; with the
# sign check after the whole call instead, cases redone, 12 fewer in 17% more time.)
_plain(F, f::Sym, asked::Bool) = F isa Sym && !asked && (!SymJ._has_imag_unit(F) || SymJ._has_imag_unit(f))

# during :auto's quick try of RischIntegrate (see _core, and the sign oracle in glue.jl)
const _QUICK = ScopedValue(false)

_istimedout(e) = isdefined(RischIntegrate, :TimedOut) && e isa RischIntegrate.TimedOut

_timed_out(lim) = isdefined(RischIntegrate, :TimedOut) ? RischIntegrate.TimedOut(lim) :
    ArgumentError("integrate: RischIntegrate's time ($lim s) is spent")
