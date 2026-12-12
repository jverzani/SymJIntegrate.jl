# piecewise functions, heaviside and dirac: interval by interval (see SymJ's piecewise.jl);
# abs, sign, max and min, which the integrator does not take, as piecewise functions
# (for real x; conj(x), real(x) and imag(x) are x, x and 0, and a radical's real
# factors to even powers come out, √(x²(b² + 1)) = |x|√(b² + 1)). The assumptions
# (assume = …, or an @assuming block) decide the signs of parameter expressions the
# answer's form depends on, through the integrator's sign oracle, when the installed
# RischIntegrate has one; signs they leave open take its default.
# (floats in the integrand, which the integrator takes as the rationals they stand for:
# the answer's numbers floats again, not 27-digit fractions; found in the review)
function _integrate(ex::Sym, x::Sym; assume = nothing, kw...)
    # (a variable that is not a symbol was taken as a constant: ∫ sin(x) d(sin(x)) gave
    # sin(x)^2; SymPy #4459)
    SymJ._isnamed(x) || throw(ArgumentError("integrate: $x is not a symbol; integrate with respect to a symbol (substitute u = $x first)"))
    _iscomplex(kw) && return _integrate_complex(ex, x; assume, kw...)
    r = _unwrap(_indefinite_by_signs(ex, x; assume, kw...))
    # over ℝ, log|u| (each case under its conditions)
    A0 = something(SymJ._assumptions(assume), SymJ.Assumptions())
    if !SymJ._LOG_ABS[]
    elseif r isa Sym
        r = _log_abs(r, x, A0)
    elseif r isa SymJ.Cases
        cs = [c => (v isa Sym ? _log_abs(v, x, something(SymJ._with_fact(A0, SymJ.FactAnd(Any[c...])), A0)) : v) for (c, v) in r.cases]
        r = SymJ.Cases{typejoin(map(c -> typeof(c.second), cs)...)}(cs)
    end
    # exp(c log u) as u^c, the integrand's own form (xⁿ log x had exp(n log x) back)
    r isa Sym && (r = SymJ._exp_log_powers(r))
    r isa Sym && !SymJ._isexactex(ex) ? SymJ._floatify(r) : r
end

# domain = :complex (RischIntegrate #226, experimental): a local antiderivative in a complex
# variable x, F′ = f as a holomorphic derivative, one answer for every real value of the
# parameters. _indefinite's steps that do not take x real (a constant factor outside, the
# values the assumptions fix, unknown functions held as integrals, total derivatives), and
# none of those that do: no log|u| (the answer's log(u) is the complex logarithm on
# purpose), no abs, sign, max or min as piecewise functions, no conj(x), real(x), imag(x)
# as x, x, 0, no |x| out of a radical, no cases on the signs of parameters (RischIntegrate
# needs no sign oracle there). abs, sign and conj of x, not holomorphic, give
# RischNotImplemented. An answer with special functions is an expression
# (_unwrap_complex); one with implicit root sums is RischIntegrate's
# ComplexIntegralWithRootSums, returned as it is.
_iscomplex(kw) = get(kw, :domain, nothing) === :complex
function _integrate_complex(ex::Sym, x::Sym; assume = nothing, kw...)
    r = _unwrap(_indefinite(ex, x; assume, kw...))
    r isa Sym || return r
    r = SymJ._exp_log_powers(r)
    SymJ._isexactex(ex) ? r : SymJ._floatify(r)
end

# An antiderivative over ℝ: its terms c log(u), c free of x, with u real and not known
# positive (under A, x and the parameters real), as c log|u|: ∫ 1/x dx = log|x|, valid on
# both sides of 0 where log(x) is complex for x < 0 (Rubi, Mathematica and SymPy, over ℂ,
# give log(x)). A log times a factor in x keeps its form (x log x - x for ∫ log x: the
# integrand itself needs x > 0).
function _log_abs(F::Sym, x::Sym, A::SymJ.Assumptions)
    reals = Any[v ∈ SymJ.ℝ for v in SymJ._sort_by_name!(collect(SymJ.free_symbols(F))) if SymJ._isnamed(v)]
    B = something(SymJ._with_fact(A, SymJ.FactAnd(reals)), A)
    function fix(t::Sym)
        # t = (factors free of x) * log(u)
        lg, rest = nothing, SymJ.ONE
        if t.kind == SymJ.FN && t.name === :log && length(t.args) == 1
            lg = t
        elseif t.kind == SymJ.MUL
            for (b, p) in zip(t.args, t.exps)
                if b.kind == SymJ.FN && b.name === :log && length(b.args) == 1 && SymJ.has(b, x) && isone(p) && lg === nothing
                    lg = b
                elseif SymJ.has(b, x) || SymJ.has(p, x)
                    return t
                end
            end
            lg === nothing && return t
            rest = t / lg
        else
            return t
        end
        u = lg.args[1]
        (SymJ.has(u, x) && !(u.kind == SymJ.FN && u.name === :abs)) || return t
        SymJ._has_imag_unit(u) && return t
        SymJ._isreal(u, _radicand_signs(u, x, B)) === true || return t
        SymJ._signs(u, B) == SymJ._POS && return t
        rest * log(abs(u))
    end
    F.kind == SymJ.ADD || return fix(F)
    Sym(F.num) + SymJ._add_many(fix(Sym(c) * t) for (c, t) in zip(F.coefs, F.args))
end

# A with the sign of each parameter radicand of an even root in u (free of x) that the sign
# oracle decides from a fact as a fact itself: √(-1/(a b)) is real under a b < 0, which the
# realness test alone does not see (∫ 1/(a x² + b) dx, case a b < 0, as a log|u|)
function _radicand_signs(u::Sym, x::Sym, A::SymJ.Assumptions)
    rads = Sym[]
    evenroot(e) = e isa Sym && e.kind == SymJ.NUMBER && (q = SymJ.unwrap_const(e); q isa Rational && iseven(denominator(q)))
    keep(b) = !SymJ.has(b, x) && SymJ._hassymbol(b) && !any(r -> isequal(r, b), rads) && push!(rads, b)
    SymJ._has_node(u, t -> begin
        t.kind == SymJ.MUL && for (b, e) in zip(t.args, t.exps); evenroot(e) && keep(b); end
        t.kind == SymJ.POW && evenroot(t.args[2]) && keep(t.args[1])
        false
    end)
    isempty(rads) && return A
    oracle = _sign_oracle(A)
    for r in rads
        s = oracle(r)
        s in (1, -1) || continue
        A = something(SymJ._with_fact(A, SymJ.Relation(s == 1 ? :gt : :lt, r, SymJ.ZERO)), A)
    end
    A
end

# The antiderivative by cases on the signs of parameter expressions that its form depends
# on, as definite integrate gives them (decision 7 of the default-assumptions doc): the
# integrator's sign oracle records each sign the assumptions leave open, and the integral
# is taken again with that expression > 0 and < 0 (its zero excluded: generic parameter
# values), splitting again on signs still open, at most 3 deep. ∫ 1/(x² + a) dx is
# atan(x/√a)/√a for a > 0 and a log for a < 0 (it was the atan form, complex for a < 0).
# Cases that are one answer are merged: the two signs of an expression giving answers equal
# up to expansion (√(a² - x²): a√(a²)(…) either way) are one case, and the same answer in
# every case is the answer. A case where the integrand is nowhere real (√(a x² + b) with
# a, b < 0) is dropped, integration being over ℝ. Without an oracle in the installed
# RischIntegrate, the generic form, as before.
function _indefinite_by_signs(ex::Sym, x::Sym; assume = nothing, kw...)
    (_has_oracle() && !haskey(kw, :sign)) || return _indefinite(ex, x; assume, kw...)
    A0 = SymJ._assumptions(assume)
    A0 === nothing && (A0 = SymJ.Assumptions())
    # leaves (conditions, assumptions, answer)
    function split(B, conds, depth)
        asked = Sym[]
        base = _sign_oracle(B)
        oracle = function (p)
            s = base(p)
            q = _oracle_sym(p)
            # (not during :auto's quick try of RischIntegrate: an answer that needs a sign is
            # not taken from it, so its questions are not cases to split on; see _core)
            s === nothing && q !== nothing && !_QUICK[] && SymJ._hassymbol(q) && !SymJ.has(q, x) && !any(t -> isequal(t, q), asked) && push!(asked, q)
            s
        end
        r = _indefinite(ex, x; assume = B, kw..., sign = oracle)
        leaf = Any[(conds, B, r)]
        (isempty(asked) || depth >= 3 || !(r isa Sym || r isa RischIntegrate.IntegralWithRootSums)) && return leaf
        p = first(asked)
        sub = Vector{Any}[]
        for op in (:gt, :lt)
            # (the fact as the integrator asks it, so its oracle decides it; the condition
            # shown solved: a < 0 for -1/(4a) > 0)
            raw = SymJ.Relation(op, p, SymJ.ZERO)
            B2 = SymJ._with_fact(B, raw)
            (B2 === nothing || B2 === B) && continue
            push!(sub, filter(l -> !_nowhere_real(ex, x, l[2]), split(B2, vcat(conds, Any[SymJ._solved_for(raw)]), depth + 1)))
        end
        out = reduce(vcat, sub; init = Any[])
        isempty(out) && return leaf
        length(sub) == 2 && all(l -> length(l) == 1, sub) && _same_answer(sub[1][1][3], sub[2][1][3]) && return Any[(conds, B, sub[1][1][3])]
        out
    end
    leaves = split(A0, Any[], 0)
    vals = [l[3] for l in leaves]
    (length(leaves) == 1 || all(v -> _same_answer(v, vals[1]), vals)) && return vals[1]
    T = typejoin(map(typeof, vals)...)
    SymJ.Cases{T}([SymJ._simplify_conds(Vector{Any}(l[1]), A0) => l[3] for l in leaves])
end

# answers equal as written or up to expansion
_same_answer(u, v) = isequal(u, v) || u isa Sym && v isa Sym && (try iszero(SymJ.expand(u - v)) catch; false end)

# Is ex nowhere real for real x, under the facts of A (the parameters real): an even root of an expression in x
# negative for every real x (√(a x² + b) with a < 0, b < 0)?
function _nowhere_real(ex::Sym, x::Sym, A)
    ps = Sym[p for p in SymJ.free_symbols(ex) if SymJ._isnamed(p)]
    B = something(SymJ._with_fact(A, SymJ.FactAnd(Any[p ∈ SymJ.ℝ for p in ps])), A)
    # a parameter's sign the facts imply but don't state (a < 0 from -b/a < 0 and b < 0:
    # a > 0 contradicts them)
    for p in ps
        SymJ.has(p, x) && continue
        for (op, other) in ((:gt, :lt), (:lt, :gt))
            if SymJ._with_fact(B, SymJ.Relation(op, p, SymJ.ZERO)) === nothing
                B = something(SymJ._with_fact(B, SymJ.Relation(other, p, SymJ.ZERO)), B)
                break
            end
        end
    end
    evenroot(e) = e isa Sym && e.kind == SymJ.NUMBER && (q = SymJ.unwrap_const(e); q isa Rational && iseven(denominator(q)))
    neg(r) = SymJ.has(r, x) && SymJ._signs(r, B) == SymJ._NEG
    SymJ._has_node(ex, t -> t.kind == SymJ.MUL && any(((b, e),) -> evenroot(e) && neg(b), zip(t.args, t.exps)) ||
        t.kind == SymJ.POW && evenroot(t.args[2]) && neg(t.args[1]))
end

# a Poly integrated as its expression (it reached the integrator as an opaque leaf;
# SymPy #4196)
# _integrate(ex) with no variable: the unevaluated integrals in ex (SymJ.Integral, or those
# integrate left) carried out, innermost first; one that cannot be is kept as it is (a
# definite one with no elementary antiderivative is kept by integrate itself, valued by
# quadrature). A Cases answer replaces a whole-expression integral only. No integral in ex:
# RischIntegrate's error (no variable of integration)
function _integrate(ex::Sym; assume = nothing, kw...)
    SymJ._has_node(ex, t -> t.kind == SymJ.FN && t.name === :Integral) ||
        throw(ArgumentError("integrate: no variable of integration (integrate(ex, x) or integrate(ex, (x, a, b))), and no unevaluated integral in $ex"))
    function carry(t::Sym)
        SymJ._replace_walk(t) do u
            (u.kind == SymJ.FN && u.name === :Integral && length(u.args) in (2, 4)) || return nothing
            f = carry(u.args[1])
            v = try
                length(u.args) == 2 ? _integrate(f, u.args[2]; assume, kw...) :
                    _integrate(f, (u.args[2], u.args[3], u.args[4]); assume, kw...)
            catch err
                err isa InterruptException && rethrow()
                nothing
            end
            keep = SymJ._mkfn_node(:Integral, Sym[f; u.args[2:end]])
            v isa Sym ? v : keep
        end
    end
    # (a Cases for the whole expression when it is one integral)
    if ex.kind == SymJ.FN && ex.name === :Integral
        f = carry(ex.args[1])
        v = try
            length(ex.args) == 2 ? _integrate(f, ex.args[2]; assume, kw...) :
                _integrate(f, (ex.args[2], ex.args[3], ex.args[4]); assume, kw...)
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        return v isa Union{Sym,SymJ.Cases} ? v : SymJ._mkfn_node(:Integral, Sym[f; ex.args[2:end]])
    end
    carry(ex)
end
_integrate(p::SymJ.Poly, x::Sym; kw...) = _integrate(Sym(p), x; kw...)
_integrate(p::SymJ.Poly, xabs::Tuple...; kw...) = _integrate(Sym(p), xabs...; kw...)

# an answer by cases (an inner definite integral's) integrated case by case, each with
# its conditions among the assumptions; an infinite value or an error stays (SymPy #23610)
function _integrate(cs::SymJ.Cases, x::Sym; assume = nothing, kw...)
    SymJ._isnamed(x) || throw(ArgumentError("integrate: $x is not a symbol"))
    A0 = something(SymJ._assumptions(assume), SymJ.Assumptions())
    SymJ.Cases{Any}(Any[c.first => _case_integral(c.second, c.first, x, A0; kw...) for c in cs.cases])
end
function _case_integral(v, conds, x::Sym, A0; kw...)
    v isa Exception && return v
    v = Sym(v)
    SymJ._isinfpt(v) && return v
    A = A0
    for c in conds
        B = try SymJ._with_fact(A, c) catch err; err isa ArgumentError || rethrow(); nothing end
        B === nothing || (A = B)
    end
    try
        _integrate(v, x; assume = A, kw...)
    catch err
        err isa InterruptException && rethrow()
        err
    end
end

# (the definite integrals take the answer as it is: a ₂F₁ term holds only where its
# radicand is positive, which they check numerically)
function _indefinite(ex::Sym, x::Sym; assume = nothing, kw...)
    # a factor free of x outside (1/√(2π) beside √2 made a constant field the integrator
    # does not take; SymPy #22075)
    c, t = SymJ._split_kfree(ex, x)
    if !isone(c) && SymJ._hassymbol(t) && !(c.kind == SymJ.NUMBER)
        r = try _indefinite(t, x; assume, kw...) catch err; err isa InterruptException && rethrow(); nothing end
        r isa Sym && return c * r
        r isa SymJ.Cases && return SymJ._map_cases(v -> v isa Sym ? c * v : v, r)
    end
    A = SymJ._assumptions(assume)
    # values the facts fix (k ~ 0, n ~ -1) substituted first: the generic answer e^(kx)/k
    # is not defined there (SymPy #6985); x itself is not given a value
    if A !== nothing && !isempty(A.subst) && !haskey(A.subst, x)
        sub = collect(A.subst)
        ex2 = subs(ex, sub...)
        isequal(ex2, ex) || return _indefinite(ex2, x; assume, kw...)
    end
    # sin and cos of quadratics in Fresnel integrals (RischIntegrate gives erf of (-1)^(1/4)
    # multiples), the rest integrated
    fr = SymJ._fresnel_split(ex, x, A)
    if fr !== nothing
        F, rest = fr
        iszero(rest) && return F
        R = _indefinite(rest, x; assume, kw...)
        R isa Sym && return F + R
        R isa SymJ.Cases && return SymJ._map_cases(v -> v isa Sym ? F + v : v, R)
        return R
    end
    if A !== nothing && _has_oracle() && !haskey(kw, :sign) && !_iscomplex(kw)
        kw = (; sign = _sign_oracle(A), kw...)
    end
    # values of unknown functions free of x (f(1)) are constants: symbols in their place
    # while integrating (RischIntegrate takes no SymFunction; SymPy #14796)
    ucs = SymJ._unknown_consts!(Sym[], ex, x)
    if !isempty(ucs)
        ps = [c => Sym(Symbol("ω_f", i)) for (i, c) in enumerate(ucs)]
        r = _indefinite(subs(ex, ps...), x; assume, kw...)
        back = [p.second => p.first for p in ps]
        r isa SymJ.Cases && return SymJ._map_cases(v -> v isa Sym ? subs(v, back...) : v, r)
        return r isa Sym ? subs(r, back...) : r
    end
    # terms with an unknown function of x: held as ∫ f(x) dx, the rest integrated
    rest, held = _split_opaque(ex, x)
    P = _total_derivative(held, x)                 # (f'g + fg' = (fg)'; SymPy #6958)
    if P !== nothing
        return iszero(rest) ? P : _integrate(rest, x; assume, kw...) + P
    end
    if !isempty(held)
        # (∫ u'(x) dx = u(x): dsolve(f' ~ a g', f(x)) kept ∫ g'(x) dx; SymPy #13691)
        H = SymJ._add_many(c * something(_deriv_antider(g, x), SymJ._hasfn(g, :dirac) ? SymJ._integrate_dirac(g, x) : nothing,
                                         SymJ._mkfn_node(:Integral, Sym[g, x])) for (c, g) in held)
        return iszero(rest) ? H : _integrate(rest, x; assume, kw...) + H
    end
    integ = f -> _core(f, x; kw...)
    # (over ℂ: the integrand as it is; what follows takes x and the parameters real)
    _iscomplex(kw) && return integ(ex)
    # x and the parameters real (decision 1 of the default-assumptions doc: integrate works
    # over ℝ, where Rubi, Mathematica and SymPy work over ℂ); facts given that say otherwise
    # are kept as they are, with x alone real
    ps = Sym[p for p in SymJ._sort_by_name!(collect(SymJ.free_symbols(ex))) if SymJ._isnamed(p) && !SymJ._eq(p, x)]
    A1 = something(A, SymJ.Assumptions())
    Ax = SymJ._with_fact(A1, SymJ.FactAnd(Any[v ∈ SymJ.ℝ for v in vcat([x], ps)]))
    rs = Ax === nothing ? (x,) : (x, ps...)
    Ax === nothing && (Ax = SymJ._with_fact(A1, x ∈ SymJ.ℝ))
    ex = SymJ._realsyms(ex, rs)
    Ax === nothing || (ex = SymJ._split_radicals(ex, Ax))
    # real and imaginary parts the assumptions resolve (|exp(w)|² = exp(2 re w) with
    # re w a rational function; SymPy #26102)
    if Ax !== nothing && SymJ._has_fn(ex, (:real, :imag, :conj, :abs))
        ex = SymJ._refine(ex, Ax)
    end
    SymJ._haspieces(ex, x) && return SymJ.with(() -> SymJ._integrate_pieces(ex, x, integ), SymJ._PIECES_ASSUME => Ax)
    # a piecewise function of the parameters only (u(y) in (x - u(y))²): a constant for the
    # integrator, put back after (the integrator compared its conditions as numbers)
    SymJ._has_fn(ex, (:piecewise,)) && return SymJ._integ_xfree_pieces(integ, ex, x)
    try
        integ(ex)
    catch err
        err isa InterruptException && rethrow()
        pw = SymJ.piecewise(ex)
        if !SymJ._haspieces(pw, x)
            # |z| of a complex z with parameters, as for the pieces of |x - y|, for real
            # parameters: |exp(2πix) + exp(2πiy)| is √2 √(cos(2π(x - y)) + 1). (Only with
            # RischIntegrate's answers for √(1 + cos x) continuous across its zeros, from
            # its sign_jump_correction: before, a definite integral over part of a period
            # took the jump, ∫₀^½ at y = 0.8 came out -0.889, not 0.384.)
            isdefined(RischIntegrate, :sign_jump_correction) || rethrow()
            Ar = Ax
            for s in SymJ.free_symbols(ex)
                Ar === nothing && break
                Ar = SymJ._with_fact(Ar, s ∈ SymJ.ℝ)
            end
            (Ar === nothing || !SymJ._has_fn(ex, (:abs,))) && rethrow()
            er = SymJ._refine(ex, Ar)
            isequal(er, ex) && rethrow()
            return integ(er)
        end
        SymJ.with(() -> SymJ._integrate_pieces(pw, x, integ), SymJ._PIECES_ASSUME => Ax)
    end
end

# an answer with no root sums is its elementary part, an expression like any other
# (x*₂F₁(…) for 1/sqrt(1 + x^3), whose limit failed on the wrapper; SymPy #24879)
# A ₂F₁ term (HypTerm, c α^q x^(m+1)/(m+1) ₂F₁(-q, (m+1)/n; (m+1)/n + 1; -βxⁿ/α)) is
# such an expression too.
function _unwrap(r)
    _iscomplexwrapper(r) && return _unwrap_complex(r)
    r isa RischIntegrate.IntegralWithRootSums || return r
    isdefined(RischIntegrate, :HypTerm) || return r                      # (RischIntegrate 1.0)
    (r.elementary isa Union{Sym,Number} && all(t -> t isa RischIntegrate.HypTerm, r.rootsums)) || return r
    Sym(r.elementary) + SymJ._add_many(_hypterm(h) for h in r.rootsums)
end
# domain = :complex: RischIntegrate's ComplexIntegralWithRootSums (1.7) holds as terms what
# real mode gives as expressions, Ei, Si, Ci, Li₂, erfi of a Gaussian, and real mode's own
# answer kept for its complex check (ComplexSpecialTerm: atanh(x)/x, its li2 terms). An
# answer made only of such terms is their sum, an expression like real mode's (casbench's
# bench H took the wrapper for a Sym: its check failed). Implicit root sums keep the wrapper,
# as real mode keeps an IntegralWithRootSums.
_iscomplexwrapper(r) = isdefined(RischIntegrate, :ComplexIntegralWithRootSums) &&
    r isa RischIntegrate.ComplexIntegralWithRootSums
function _unwrap_complex(r)
    el = _csym(r.elementary)
    el === nothing && return r
    ts = Sym[]
    for t in r.rootsums
        s = _complex_term(t)
        s === nothing && return r
        push!(ts, s)
    end
    el + SymJ._add_many(ts)
end
_csym(v) = v isa Sym ? v : v isa Number ? Sym(v) : nothing
# a term as an expression (RischIntegrate's show of each term), or nothing
function _complex_term(t)
    parentmodule(typeof(t)) === RischIntegrate || return nothing
    k = nameof(typeof(t))
    fn(name, args...) = SymJ.apply_function(name, Sym[args...])
    S(f) = (v = _csym(getfield(t, f)); v === nothing ? throw(ArgumentError("not a term")) : v)
    try
        k === :ComplexSpecialTerm && return S(:t)
        k === :ComplexEiTerm && return S(:c) * exp(S(:p)) * fn(:expinti, S(:arg))
        k === :ComplexSinintTerm && return S(:c) * fn(:sinint, S(:arg))
        k === :ComplexCosintTerm && return S(:c) * fn(:cosint, S(:arg))
        if k === :ComplexDilogTerm
            v, kk = S(:v), S(:k)
            return S(:c) * (log(v) * log(1 - v / kk) + fn(:li2, v / kk))
        end
        if k === :ComplexGaussianTerm
            A = S(:A)
            return S(:c) * exp(S(:p)) * sqrt(Sym(π)) / (2 * sqrt(A)) * fn(:erfi, sqrt(A) * S(:arg))
        end
        if k === :ComplexGaussianPair
            a, b = _complex_term(t.first), _complex_term(t.second)
            return a === nothing || b === nothing ? nothing : a + b
        end
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
    nothing                                 # (root sums)
end

# a series, term by term (SymPy #4831)
_integrate(s::SymJ.SymSeries, x::SymJ.Sym; kw...) = SymJ._integrate_series(s, x)

# d/dx of an answer with root sums: the elementary part's derivative plus each RootSum's,
# exact in ℚ(x) by RischIntegrate (diff of ∫ (4x - 5)/(x⁵ - x + 1) was a MethodError;
# SymPy #5231)
# (domain = :complex: its wrapper the same way, special-function terms as expressions)
function _diff_rootsums(F, x::SymJ.Sym)
    u = _unwrap(F)
    u isa SymJ.Sym && return diff(u, x)
    string(x) == F.var || throw(ArgumentError("diff: the integral is in $(F.var), not $x"))
    upoly(p) = SymJ._add_many(SymJ.Sym[Sym(SymJ.SymNumber(c)) * x^(i - 1) for (i, c) in enumerate(p.c)])
    d = diff(Sym(F.elementary), x)
    for rs in F.rootsums
        t = _iscomplexwrapper(F) ? _complex_term(rs) : nothing
        t === nothing || (d += diff(t, x); continue)
        r = _iscomplexwrapper(F) ? _pole_rootsum_derivative(rs, x) : nothing
        r === nothing || (d += r; continue)
        (rs isa RischIntegrate.RootSum && (rs.arg === nothing || string(rs.arg) == F.var)) ||
            throw(ArgumentError("diff: a root sum of this kind is not supported"))
        q = RischIntegrate.rootsum_derivative(rs)
        d += upoly(q.num) / upoly(q.den)
    end
    SymJ.cancel(d)
end

# d/dx of complex mode's Σ_{D(α) = 0} S(α) log(x - α) (D squarefree, from Hermite
# reduction): Σ S(α)/(x - α) = P/D with P = S D′ mod D, as P(α) = S(α) D′(α) and deg P <
# deg D; nothing for other root sums
function _pole_rootsum_derivative(rs, x::Sym)
    nameof(typeof(rs)) === :ComplexRationalPoleRootSum || return nothing
    (rs.var == string(x)) || return nothing
    cs = map(_csym, vcat(rs.den, rs.residue))
    any(isnothing, cs) && return nothing
    poly(c) = SymJ._add_many(Sym[_csym(a) * x^(i - 1) for (i, a) in enumerate(c)])
    D, S = poly(rs.den), poly(rs.residue)
    P = rem(SymJ.Poly(SymJ.expand(S * diff(D, x)), x), SymJ.Poly(D, x))
    Sym(P) / D
end

function _hypterm(h)
    q(v) = Sym(SymJ.SymNumber(v))
    x = Sym(Symbol(h.var))
    a = q(h.m + 1) / h.n
    q(h.c) * q(h.α)^q(h.q) * x^(h.m + 1) / (h.m + 1) *
        SymJ.apply_function(:_₂F₁, Sym[-q(h.q), a, a + 1, -q(h.β) / q(h.α) * x^h.n])
end

# the ₂F₁ form of an answer on (lo, hi), where each term's radicand α + βxⁿ is positive
# (no real root inside, positive in the middle); nothing otherwise
function _symbolic_on(F, x::Sym, lo::Sym, hi::Sym)
    (F isa RischIntegrate.IntegralWithRootSums && isdefined(RischIntegrate, :HypTerm)) || return nothing
    (all(t -> t isa RischIntegrate.HypTerm, F.rootsums) && !isempty(F.rootsums)) || return nothing
    (SymJ._hassymbol(lo) || SymJ._hassymbol(hi)) && return nothing
    l, h = Float64(N(lo)), Float64(N(hi))
    for t in F.rootsums
        α, β, n = Float64(t.α), Float64(t.β), t.n
        r(v) = α + β * v^n
        # the real roots of α + β xⁿ
        q = -α / β
        roots = isodd(n) ? [sign(q) * abs(q)^(1 / n)] : q > 0 ? [q^(1 / n), -q^(1 / n)] : Float64[]
        any(z -> l < z < h, roots) && return nothing
        m = isfinite(l) && isfinite(h) ? (l + h) / 2 : isfinite(l) ? l + 1 : isfinite(h) ? h - 1 : 0.0
        r(m) > 0 || return nothing
    end
    _unwrap(F)
end

# does risch_integrate take a sign oracle (RischIntegrate with PR #70)?
const _ORACLE = Ref{Union{Nothing,Bool}}(nothing)
function _has_oracle()
    _ORACLE[] === nothing && (_ORACLE[] = any(m -> :sign in Base.kwarg_decl(m), methods(RischIntegrate.risch_integrate)))
    _ORACLE[]::Bool
end

# definite integrals: split at the integrand's singular points, one-sided limits at them
# and at ±∞, by cases on parameters; principal_value = true takes Cauchy principal values
# at the singular points inside and at ±∞ (see SymJ's definite.jl)
# (an inner integral by cases, as the integrand of an outer one: the cases the outer
# interval allows). drop_removable_singularities = true merges a case p = q into the
# general formula when its value is the formula's limit there (_drop_removable).
# (with method = :auto, RischIntegrate first: the limits at the ends and the checks for
# jumps on the interval want its real, continuous antiderivatives, where SymJOSR's generic
# ones, over ℂ, with special functions the limits do not take, failed 20 of SymJ's tests)
# (domain = :complex: RischIntegrate has no definite integrals in a complex variable)
_integrate(ex::Union{Sym,SymJ.Cases}, xab::Tuple, more::Tuple...; kw...) =
    _iscomplex(kw) ? throw(ArgumentError("integrate: definite integration with domain = :complex is not supported")) :
    with(() -> _integrate_definite(ex, xab, more...; kw...), _OPTS => _risch_first_options(_OPTS[]))
function _integrate_definite(ex::Union{Sym,SymJ.Cases}, xab::Tuple, more::Tuple...; assume = nothing,
                             principal_value::Bool = false, drop_removable_singularities::Bool = false, kw...)
    antider = (f, x, A) -> _indefinite(f, x; assume = A, kw...)
    # each integral with the outer variables in their intervals (numeric ends): the inner
    # one's cases for z < -y - 2 drop out for y, z in (0, 1) (SymPy #14096)
    function within(ts)
        facts = Any[]
        for t in ts
            length(t) == 3 || continue
            y, a, b = Sym(t[1]), Sym(t[2]), Sym(t[3])
            (SymJ._hassymbol(a) || SymJ._hassymbol(b)) && continue
            lo, hi = _less(b, a, SymJ.Assumptions()) ? (b, a) : (a, b)
            SymJ._isinfpt(lo) || push!(facts, SymJ.Relation(:ge, y, lo))
            SymJ._isinfpt(hi) || push!(facts, SymJ.Relation(:le, y, hi))
        end
        isempty(facts) && return assume
        A = SymJ._assumptions(assume)
        A === nothing && (A = SymJ.Assumptions())
        B = SymJ._with_fact(A, SymJ.FactAnd(facts))
        B === nothing ? assume : B                      # (contradicting ones: as given)
    end
    # (no elementary antiderivative: where _held_definite finds the integral
    # convergent, its value by differentiation under the integral sign (_feynman,
    # checked against quadrature), else the integral unevaluated, with its N by quadrature;
    # else the error)
    function definite(g, t, A)
        try
            _definite_integral(g, t, A, antider; principal_value)
        catch err
            (err isa RischIntegrate.NotElementary && g isa Sym && length(t) == 3) || rethrow()
            x, lo, hi = Sym(t[1]), SymJ._endpoint(t[2]), SymJ._endpoint(t[3])
            h = _held_definite(g, x, lo, hi)
            h === nothing && rethrow()
            q = try N(h) catch; NaN end
            v = q isa Real ? _feynman(g, x, lo, hi, q, _integrate) : nothing
            v === nothing ? h : v
        end
    end
    v = definite(ex, xab, within(more))
    for (i, t) in enumerate(more)
        v = definite(v, t, within(more[(i + 1):end]))
    end
    v = drop_removable_singularities ? _drop_removable(v) : v
    # (floats in the integrand, its cases or the limits: the value's numbers floats, as for
    # the antiderivative; SymPy #7334)
    inexact(w) = w isa Sym && !SymJ._isexactex(w) && !SymJ._isinfpt(w)
    if inexact(ex) || (ex isa SymJ.Cases && any(c -> inexact(c.second), ex.cases)) ||
       any(t -> any(e -> inexact(Sym(e)), t[2:end]), (xab, more...))
        fl(w) = w isa Sym ? SymJ._floatify(w) : w
        v = v isa SymJ.Cases ? SymJ._map_cases(fl, v) : fl(v)
    end
    v
end

