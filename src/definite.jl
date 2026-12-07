# Definite integrals, moved from SymJ (its src/definite.jl): ∫ₐᵇ f dx from an
# antiderivative, split at singular points, with principal values, special-integral
# rules, and differentiation under the integral sign. It works with SymJ's internals
# (assumptions, cases, limits, solve), imported here by name.
using SymJ: ADD, Assumptions, Poly, degree, Cases, DivisionByZero, E, GruntzError, FN, FUNCTION_RULES, FactAnd, HALF,
    IM, MUL, Membership, N0, N1, NUMBER, NumberSet, ONE, PI, POW, SymNumber, ZERO,
    _COND_RELS, _CR, _NEG, _NO_CHAIN, _NeedDecision, _NotFact, _POS, _RR, _TRIGFNS, _ZER,
    _add_many, _alternatives, _assumptions, _by_cases, _condsstring, _decide,
    _degenerate_subst, _endpoint, _eq, _evalc, _fact_has, _finite_value, _fn_args!,
    _fresh_dummy, _has_fn, _has_node, _hasfn, _haspieces, _hassymbol, _holds, _infsign,
    _integrate_dirac, _isN1, _isdivzero, _isexactex, _isinfpt, _isint, _isnamed, _isone,
    _ispoly_in, _isreal, _isreal_const, _map_cases, _mkfn_node, _named, _nodes,
    _param_factors, _pieces_at, _pnz, _rat, _realsyms, _refine, _relation_of,
    _replace_walk, _same_value, _settle_conditions, _sign_on, _signs, _solve_eq,
    _solve_generic, _solved_for, _sort_by_name!, _split_kfree, _summation_kab, _toint,
    _trig_period, _with_fact, _zero_sets!, add, apply_function, coeff, isexact, isfloat,
    numer_denom, piecewise, rewrite

# Definite integrals from an antiderivative F of f (glue.jl supplies F, from the
# backends). ∫ₐᵇ f dx is split at the singular points of f inside (a, b) (zeros of denominators
# and of logarithms' arguments, poles of tan, sec, cot, csc); on each piece the ends are
# F's values, or its one-sided limits at a singular point or at ±∞. Splitting also
# corrects a jump of F at such a point. A piece whose limit is infinite makes the integral
# ±∞ when all such pieces agree in sign, and an ArgumentError otherwise, as does a limit
# that does not exist. Decisions on parameters (is the singular point inside? the sign of
# a in a limit) go through _decide, so the answer is a Cases when the assumptions leave
# them open. A parameter factor of the answer's denominator is taken to be nonzero
# (generic values, as in solve; _pnz) unless the facts make it zero or its parameters
# are integers.
#
# With principal_value = true, a singular point s inside is crossed symmetrically, the
# Cauchy principal value lim_{ε→0⁺} (∫ₐ^{s-ε} + ∫_{s+ε}^b) f: its two one-sided values
# F(s⁻) - F(s⁺) become the one limit of F(s - ε) - F(s + ε); over (-∞, ∞), F(∞) - F(-∞)
# becomes the limit of F(R) - F(-R). The single limit is taken only when the one-sided
# values are not both finite, so an integral that converges keeps its value. A singular
# end is not crossed and is treated as before.

# floor(x) and ceil(x) in f, integer ends (the upper one perhaps ∞): unit interval by unit
# interval, floor(x) = k and ceil(x) = k + 1 on (k, k + 1), the pieces summed: ∫₁^∞ dx/
# floor(x)² is ζ(2), ∫₀^∞ (x - floor(x)) dx diverges (they reached the integrator; SymPy
# #8420, #8480). nothing when f has no such call or the ends are not integers.
function _floor_integral(f::Sym, x::Sym, lo, hi, assume, antider)
    _has_node(f, u -> u.kind == FN && u.name in (:floor, :ceil) && length(u.args) == 1 && _eq(u.args[1], x)) || return nothing
    intend(e) = e isa Sym && e.kind == NUMBER && isexact(e.num) && _isint(e.num)
    intend(lo) || return nothing
    infhi = hi isa Sym && _isinfpt(hi) && Float64(hi.num) > 0
    (infhi || intend(hi)) || return nothing
    k = Sym(Symbol("_fk"))
    _has_node(subs(f, floor(x) => k, ceil(x) => k), u -> u.kind == FN && u.name in (:floor, :ceil, :frac) && has(u, x)) && return nothing
    g = subs(f, floor(x) => k, ceil(x) => k + 1)
    A = _assumptions(assume)
    F = try antider(g, x, something(A, Assumptions())) catch err; err isa ArgumentError || rethrow(); return nothing end
    F isa Sym || return nothing
    piece = try cancel(subs(F, x => k + 1) - subs(F, x => k)) catch err; _isdivzero(err) || rethrow(); return nothing end
    _summation_kab(piece, k, lo, infhi ? Inf : hi - 1; assume = (k ∈ ℤ, Relation(:ge, k, lo)))
end

# an integral along a segment of the complex plane (see _definite_integral): the ends'
# values are limits along it
const _ON_PATH = ScopedValue(false)
function _complex_ends(lo::Sym, hi::Sym)
    (_hassymbol(lo) || _hassymbol(hi) || _isinfpt(lo) || _isinfpt(hi)) && return false
    v = try (_evalc(lo), _evalc(hi)) catch; return false end
    all(w -> w isa Number && isfinite(w), v) && any(w -> !iszero(imag(w)), v)
end

# the antiderivative along a path x = p(t): in t, or failing that f's in x at p(t) (csc
# of a complex linear argument is not integrated in t). (A struct with an untyped field,
# not a closure: a closure wrapping antider in a recursive call is a new type at each
# level, and inference of the extension never ended)
struct _PathAntider
    antider::Any
    f::Sym
    x::Sym
    p::Sym
    t::Sym
    g::Sym
end
function (a::_PathAntider)(g2, t2, A)
    try
        a.antider(g2, t2, A)
    catch err
        (err isa InterruptException || !_eq(t2, a.t) || !_eq(g2, a.g)) && rethrow()
        F0 = try a.antider(a.f, a.x, A) catch; rethrow(err) end
        F0 isa Sym ? subs(F0, a.x => a.p) : rethrow(err)
    end
end

# ∫ f dx over (x, lo, hi); antider(f, x, A) is an antiderivative under the assumptions A
function _definite_integral(f, xab::Tuple, assume, antider; principal_value::Bool = false)
    length(xab) == 3 || throw(ArgumentError("integrate: give the limits as (x, a, b)"))
    x, lo, hi = Sym(xab[1]), _endpoint(xab[2]), _endpoint(xab[3])
    _isnamed(x) || throw(ArgumentError("integrate: $x is not a symbol"))
    # equal finite limits: 0, for any integrand (an unknown f(x) was held as an Integral;
    # SymPy #5098)
    lo isa Sym && hi isa Sym && _eq(lo, hi) && !_isinfpt(lo) && return ZERO
    # constant ends not both real: along the segment, x = lo + t (hi - lo) for t in [0, 1],
    # so the real-interval machinery sees the cuts the path crosses, and F at the ends by
    # its limits along the path (∫ 1/z from -i to -1 was 3iπ/2, F at -1 above the cut
    # where the path comes from below; SymPy #31017)
    if lo isa Sym && hi isa Sym && _complex_ends(lo, hi)
        t = Sym(Symbol("_tpath"))
        g = subs(Sym(f), x => lo + t * (hi - lo)) * (hi - lo)
        anti = _PathAntider(antider, Sym(f), x, lo + t * (hi - lo), t, g)
        # (through an inference barrier: inferring this call inside _definite_integral's own
        # inference, a recursion with another antider type, did not end once SymEngine's methods
        # were loaded too; the docs' half circle with SymEngine and SymJ in one module)
        return with(_ON_PATH => true) do
            Base.inferencebarrier(_definite_integral)(g, (t, ZERO, ONE), assume, anti; principal_value)
        end
    end
    # over the whole line, a product with two or more deltas in x: sifted by one, δ(m x + c)
    # at a = -c/m (weight 1/|m|), the rest (the other deltas too) taken there:
    # ∫ x₂ δ(x - x₂) δ(x₂ - x₁) dx₂ = x δ(x - x₁) (SymPy #5588)
    if _isinfpt(lo) && _isinfpt(hi) && lo.num < N0 < hi.num
        r = _sift_deltas(Sym(f), x)
        r === nothing || return r
    end
    # terms with an unknown function of x are held, ∫ₐᵇ f(x) dx, the rest integrated
    rest, held = _split_opaque(Sym(f), x)
    if !isempty(held) && (P = _total_derivative(held, x)) !== nothing
        HP = subs(P, x => Sym(xab[3])) - subs(P, x => Sym(xab[2]))
        iszero(rest) && return HP
        v = _definite_integral(rest, xab, assume, antider; principal_value)
        return v isa Cases ? _map_cases(w -> w + HP, v) : v + HP
    end
    if !isempty(held)
        Hs = Sym[]
        for (c, g) in held
            F = _deriv_antider(g, x)
            # u(x) δ(x - a), u an unknown function: sifted, u(a) over the real line
            # (SymPy #6968)
            if F === nothing && _hasfn(g, :dirac)
                D = _integrate_dirac(g, x)
                if D !== nothing
                    vh, vl = _step_value_at(D, x, Sym(xab[3])), _step_value_at(D, x, Sym(xab[2]))
                    if vh !== nothing && vl !== nothing
                        push!(Hs, c * (vh - vl))
                        continue
                    end
                end
            end
            push!(Hs, c * (F === nothing ? _mkfn_node(:Integral, Sym[g, x, Sym(xab[2]), Sym(xab[3])]) :
                                           subs(F, x => Sym(xab[3])) - subs(F, x => Sym(xab[2]))))
        end
        H = _add_many(Hs)
        iszero(rest) && return H
        v = _definite_integral(rest, xab, assume, antider; principal_value)
        return v isa Cases ? _map_cases(w -> w + H, v) : v + H
    end
    A0 = _assumptions(assume)
    A0 === nothing && (A0 = Assumptions())
    # the other symbols are real, as for limit, and x too: conj(x) is x
    ps = Set{Sym}()
    for e in (Sym(f), lo, hi)
        _hassymbol(e) && union!(ps, free_symbols(e))
    end
    delete!(ps, x)
    # a parameter declared complex (w ∈ ℂ, w ∉ ℝ) is not made real: refused, since the
    # convergence conditions here are for real parameters (∫₀^∞ e^(-t(1 + iw)) came out
    # with no condition Im w < 1, and w ∉ ℝ crashed; SymPy #16242)
    for p in ps
        (get(A0.notin, p, Int8(0)) >= _RR || get(A0.dom, p, _RR) == _CR) &&
            throw(ArgumentError("integrate: a definite integral with the complex parameter $p is not supported (its convergence depends on Im $p)"))
    end
    f, lo, hi = (_realsyms(e, [x; collect(ps)]) for e in (Sym(f), lo, hi))
    r = _floor_integral(f, x, lo, hi, assume, antider)
    r === nothing || return r
    isempty(ps) || (A0 = _with_fact(A0, FactAnd(Any[p ∈ ℝ for p in _sort_by_name!(collect(ps))])))
    lo1, hi1 = lo, hi
    v = _by_cases(A0) do A
        local g, r
        sub = collect(A.subst)
        # (a case where the integrand is not defined, b = 0 in exp(-(x - a)²/b): an error
        # for that case, not for the whole; SymPy #19672)
        g, l, h = isempty(sub) ? (Sym(f), lo1, hi1) : try
            (subs(Sym(f), sub...), subs(lo1, sub...), subs(hi1, sub...))
        catch err
            _isdivzero(err) || rethrow()
            throw(ArgumentError("integrate: the integrand is not defined where $(join(("$k = $w" for (k, w) in sub), ", "))"))
        end
        # the value refined under the case's assumptions (sin(nπ) = 0 for an integer n;
        # found in the review of SymPy #24000s)
        r = _definite_degenerate(g, x, l, h, A) do g, l, h
            # failing that, once more with f simplified (cos² + sin² in a denominator, a 0);
            # failing both, a known definite integral (no antiderivative needed)
            try
                try
                    w = _definite(g, x, l, h, antider, A, principal_value)
                    # a float for an exact integral (an antiderivative in polylogarithms at
                    # algebraic points, evaluated numerically): an exact value by x → a + b - x
                    # where that applies (∫₀^π x sin x/(1 + cos² x) = π²/4 once RischIntegrate
                    # found the polylogarithms; SymPy #16396)
                    if w isa Sym && !_isexactex(w) && _isexactex(g) && !_hassymbol(l) && !_hassymbol(h) &&
                       !_isinfpt(l) && !_isinfpt(h)
                        e = try _definite_reflect(g, x, l, h, antider, A, principal_value, 1) catch err; err isa InterruptException && rethrow(); nothing end
                        e isa Sym && _isexactex(e) && (w = e)
                    end
                    w
                catch err
                    err isa InterruptException && rethrow()
                    s = try simplify(g) catch; rethrow(err) end
                    _eq(s, g) && rethrow()
                    _definite(s, x, l, h, antider, A, principal_value)
                end
            catch err
                err isa InterruptException && rethrow()
                local v
                v = _known_definite(g, x, l, h)
                v === nothing && (v = _bose_fermi_definite(g, x, l, h, A))
                v === nothing && (v = _beta_log_definite(g, x, l, h, A))
                v === nothing && (v = _gamma_power_log_definite(g, x, l, h, A))
                v === nothing && (v = _exp_power_definite(g, x, l, h, A))
                # (a Gaussian in real form once refined: |exp(w)|² with w complex; SymPy #26102)
                if v === nothing
                    Ax = _with_fact(A, x ∈ ℝ)
                    gr = Ax === nothing ? g : _refine(g, Ax)
                    v = _gaussian_definite(gr, x, l, h, A)
                end
                v === nothing && (v = _fourier_residues(g, x, l, h, A))
                v === nothing && (v = _definite_fallback(g, x, l, h, antider, A, principal_value, 1))
                v === nothing ? rethrow() : v
            end
        end
        r isa Sym && _hassymbol(r) ? _refine(r, A) : r
    end
    _tidy_constant(v)
end

# The value run(g, l, h) of the integral, with a case for each parameter factor of its
# denominator that the integrand's own denominator does not have: where it vanishes the
# formula does not hold (∫₀¹ e^{ct} dt = (e^c - 1)/c, but 1 at c = 0; SymPy #27280), and
# the integral is computed again with that value substituted
function _definite_degenerate(run, g::Sym, x::Sym, l::Sym, h::Sym, A::Assumptions)
    v = run(g, l, h)
    (v isa Sym && _hassymbol(v)) || return v
    # (denominators inside functions and radicals too: √(1/M² + 1) is not defined at
    # M = 0, where a simpler form of 4/((M + M√(1/M² + 1))² - 1) has it)
    function nested_dens!(dens, e)
        _replace_walk(e) do t
            if t.kind == POW && t.args[2].kind == NUMBER && t.args[2].num < N0 && _hassymbol(t.args[1])
                push!(dens, t.args[1])
            elseif t.kind == MUL
                for (b, q) in zip(t.args, t.exps)
                    q.kind == NUMBER && q.num < N0 && _hassymbol(b) && push!(dens, b)
                end
            end
            nothing
        end
        dens
    end
    # the integrand's own, nested ones included: exp(-(x - a)²/b) is not defined at b = 0,
    # so that is no case to integrate again (it divided by zero; SymPy #19672)
    owndens = nested_dens!(Sym[numer_denom(g)[2]], g)
    own = unique(Sym[f for d in owndens for f in _param_factors(d, (x,))])
    dens = nested_dens!(Sym[numer_denom(cancel(v))[2]], v)
    D = Sym[]
    for d in dens, f in _param_factors(d, (x,))
        any(o -> cancel(o / f).kind == NUMBER, own) || any(o -> _eq(o, f), D) || push!(D, f)
    end
    isempty(D) && return v
    ps = _degenerate_subst(D, A, (x,))
    ps === nothing && return v
    _alternatives(ps) do p
        _definite_degenerate(run, subs(g, p), x, subs(l, p), subs(h, p), A)
    end
end

## definite integrals known without an antiderivative

# ∫₀^{π/2} sinᵃx cosᵇx dx = B((a+1)/2, (b+1)/2)/2 = Γ(p)Γ(q)/(2Γ(p+q)), for rational
# a, b > -1 (tan, cot, sec, csc as powers of sin and cos), times a constant; else nothing
function _known_definite(f::Sym, x::Sym, lo::Sym, hi::Sym)
    (iszero(lo) && _eq(hi, PI / 2)) || return nothing
    c, a, b = ONE, N0, N0
    fs = f.kind == MUL ? [(Sym(f.num), ONE); [(u, q) for (u, q) in zip(f.args, f.exps)]] : [(f, ONE)]
    for (u, q) in fs
        if !has(u, x) && !has(q, x)
            c *= u^q
            continue
        end
        if u.kind == POW && !has(u.args[2], x)
            u, q = u.args[1], expand(u.args[2] * q)
        end
        (q.kind == NUMBER && isexact(q.num)) || return nothing
        (u.kind == FN && length(u.args) == 1 && _eq(u.args[1], x)) || return nothing
        k = q.num
        u.name === :sin ? (a += k) : u.name === :cos ? (b += k) :
        u.name === :tan ? (a += k; b -= k) : u.name === :cot ? (a -= k; b += k) :
        u.name === :csc ? (a -= k) : u.name === :sec ? (b -= k) : return nothing
    end
    (a > SymNumber(-1) && b > SymNumber(-1)) || return nothing
    p, q = Sym((a + N1) / SymNumber(2)), Sym((b + N1) / SymNumber(2))
    gs = (_gamma_exact(p), _gamma_exact(q), _gamma_exact(p + q))
    c * gs[1] * gs[2] / (2gs[3])
end

# ∫₀¹ c x^(a-1) (1 - x)^(b-1) log(x) dx = c B(a, b)(ψ(a) - ψ(a + b)), with log(1 - x)
# ψ(b) for ψ(a): ∂B/∂a and ∂B/∂b, for a, b > 0 (decided); nothing otherwise (no
# elementary antiderivative; SymPy #12456)
function _beta_log_definite(f::Sym, x::Sym, lo::Sym, hi::Sym, A::Assumptions)
    (iszero(lo) && isone(hi)) || return nothing
    fs = f.kind == MUL ? [(Sym(f.num), ONE); [(u, q) for (u, q) in zip(f.args, f.exps)]] :
         f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
    c, p, q, L = ONE, ZERO, ZERO, nothing
    omx = expand(1 - x)
    for (u, e) in fs
        if !has(u, x) && !has(e, x)
            c *= u^e
            continue
        end
        has(e, x) && return nothing
        if _eq(u, x)
            p += e
        elseif _eq(expand(u), omx)
            q += e
        elseif L === nothing && isone(e) && u.kind == FN && u.name === :log && length(u.args) == 1 &&
               (_eq(u.args[1], x) || _eq(expand(u.args[1]), omx))
            L = _eq(u.args[1], x) ? :x : :omx
        else
            return nothing
        end
    end
    L === nothing && return nothing
    a, b = expand(p + 1), expand(q + 1)
    (_decide(Relation(:gt, a, ZERO), A) && _decide(Relation(:gt, b, ZERO), A)) || return nothing
    Γ(w) = apply_function(:gamma, Sym[w])
    ψ(w) = apply_function(:digamma, Sym[w])
    c * Γ(a) * Γ(b) / Γ(a + b) * (ψ(L === :x ? a : b) - ψ(a + b))
end

# ∫₀¹ c x^m (-log x)^s dx = c Γ(s + 1)/(m + 1)^(s + 1) for m > -1, s > -1 (decided);
# log(1/x) = -log x. nothing otherwise (SymPy #11876)
function _gamma_power_log_definite(f::Sym, x::Sym, lo::Sym, hi::Sym, A::Assumptions)
    (iszero(lo) && isone(hi)) || return nothing
    fs = f.kind == MUL ? [(Sym(f.num), ONE); [(u, q) for (u, q) in zip(f.args, f.exps)]] :
         f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
    c, m, s = ONE, ZERO, nothing
    for (u, e) in fs
        if !has(u, x) && !has(e, x)
            c *= u^e
            continue
        end
        has(e, x) && return nothing
        if _eq(u, x)
            m += e
        elseif s === nothing && u.kind == FN && u.name === :log && length(u.args) == 1 && _eq(u.args[1], 1 / x)
            s = e                                    # log(1/x)^e
        elseif s === nothing && u.kind == MUL && isone(-u.num) && length(u.args) == 1 && _eq(u.args[1], log(x)) && isone(u.exps[1])
            s = e                                    # (-log x)^e
        else
            return nothing
        end
    end
    s === nothing && return nothing
    (_decide(Relation(:gt, m, Sym(-1)), A) && _decide(Relation(:gt, s, Sym(-1)), A)) || return nothing
    c * apply_function(:gamma, Sym[s + 1]) / (m + 1)^(s + 1)
end

# ∫₀ᵇ C e^(u₀ - a x^p) dx = C e^(u₀) γ(1/p, a bᵖ)/(p a^(1/p)), a > 0 (decided), p > 0, b > 0
# a number: the lower incomplete gamma γ(s, z) = Γ(s) - Γ(s, z) (SymPy #11845); nothing
# otherwise
function _exp_power_definite(f::Sym, x::Sym, lo::Sym, hi::Sym, A::Assumptions)
    (iszero(lo) && !_isinfpt(hi) && !_hassymbol(hi)) || return nothing
    (try N(hi) > 0 catch; false end) || return nothing
    fs = f.kind == MUL ? [(Sym(f.num), ONE); [(u, q) for (u, q) in zip(f.args, f.exps)]] : [(f, ONE)]
    C, u = ONE, nothing
    for (b, e) in fs
        if !has(b, x) && !has(e, x)
            C *= b^e
        elseif b === E && u === nothing
            u = expand(e)
        elseif b.kind == POW && b.args[1] === E && u === nothing && !has(e, x)
            u = expand(b.args[2] * e)
        else
            return nothing
        end
    end
    u === nothing && return nothing
    terms = u.kind == ADD ? [(Sym(c), t) for (c, t) in zip(u.coefs, u.args)] : [(ONE, u)]
    u0 = u.kind == ADD ? Sym(u.num) : ZERO
    k, p = nothing, nothing
    for (c, t) in terms
        if !has(t, x)
            u0 += c * t
            continue
        end
        k === nothing || return nothing
        tt = c * t
        cf = tt.kind == MUL ? (tt / prod((b^q for (b, q) in zip(tt.args, tt.exps) if has(b, x)); init = ONE)) : ONE
        xp = expand(tt / cf)
        xp.kind == POW && _eq(xp.args[1], x) && xp.args[2].kind == NUMBER && isexact(xp.args[2].num) && xp.args[2].num > N0 ||
            (_eq(xp, x) ? (xp = x^ONE) : return nothing)
        k, p = cf, (xp.kind == POW ? xp.args[2] : ONE)
    end
    (k === nothing || has(k, x) || isone(p)) && return nothing          # (e^(-ax) is elementary)
    a = -k
    _decide(Relation(:gt, a, ZERO), A) || return nothing
    s = 1 / p
    z = a * hi^p
    lowerγ = apply_function(:gamma, Sym[s]) - apply_function(:gamma, Sym[s, z])
    C * exp(u0) * lowerγ / (p * a^s)
end

# ∫₀^∞ c xᵖ/(e^(ax) ∓ 1) dx, a > 0 (decided): Γ(p+1) ζ(p+1)/a^(p+1) for -1 (Bose–Einstein,
# p > 0), (1 - 2^(-p)) Γ(p+1) ζ(p+1)/a^(p+1) for +1 (Fermi–Dirac, p > -1; log(2)/a at
# p = 0). SymPy #24431, where the residue criterion rightly finds no antiderivative.
function _bose_fermi_definite(f::Sym, x::Sym, lo::Sym, hi::Sym, A::Assumptions)
    (iszero(lo) && _isinfpt(hi) && _infsign(hi) > 0) || return nothing
    fs = f.kind == MUL ? [(u, q) for (u, q) in zip(f.args, f.exps)] : f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
    c = f.kind == MUL ? Sym(f.num) : ONE
    p, a, σ = ZERO, nothing, nothing
    for (u, q) in fs
        if !has(u, x) && !has(q, x)
            c *= u^q
        elseif _eq(u, x) && q.kind == NUMBER && isexact(q.num)
            p += q
        elseif a === nothing && q.kind == NUMBER && _isN1(-q.num) && u.kind == ADD && length(u.args) == 1 &&
               _isN1(u.coefs[1]) && abs(u.num) == N1 && u.args[1].kind == POW && u.args[1].args[1] === E
            w = u.args[1].args[2]
            a = cancel(w / x)
            has(a, x) && return nothing
            σ = u.num
        else
            return nothing
        end
    end
    a === nothing && return nothing
    _decide(Relation(:gt, a, ZERO), A) || return nothing
    s1 = p + 1
    if σ < N0
        p.num > N0 || return nothing
        return c * apply_function(:gamma, Sym[s1]) * apply_function(:zeta, Sym[s1]) / a^s1
    end
    p.num > SymNumber(-1) || return nothing
    iszero(p) && return c * log(Sym(2)) / a
    c * (1 - Sym(2)^(-p)) * apply_function(:gamma, Sym[s1]) * apply_function(:zeta, Sym[s1]) / a^s1
end

# ∫ℝ R(x) e^(iωx) dx for a rational R = N/D with deg D ≥ deg N + 1, no real poles and
# simple poles, ω real and nonzero: 2πi Σ Res over the upper half-plane for ω > 0, -2πi Σ
# Res over the lower for ω < 0 (Jordan's lemma); cos(ωx) and sin(ωx) through e^(±iωx).
# ∫ℝ cos x/(1 + x²) dx = π/e (SymPy #6136, #6348). nothing when it does not apply.
function _fourier_residues(f::Sym, x::Sym, lo::Sym, hi::Sym, A::Assumptions)::Union{Nothing,Sym}
    (_isinfpt(lo) && _infsign(lo) < 0 && _isinfpt(hi) && _infsign(hi) > 0) || return nothing
    fs = f.kind == MUL ? [(u, q) for (u, q) in zip(f.args, f.exps)] : f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
    R = f.kind == MUL ? Sym(f.num) : ONE
    ω, trig = nothing, nothing
    lin(u) = _ispoly_in(u, x) && degree(Poly{Sym}(expand(u), [x]), x) == 1
    for (u, q) in fs
        if u === E && ω === nothing && trig === nothing && lin(q) && iszero(coeff(expand(q), x, 0))
            w = expand(coeff(expand(q), x, 1) / IM)
            _isreal(w, A) === true || return nothing
            ω = w
        elseif u.kind == FN && u.name in (:cos, :sin) && _isone(q) && ω === nothing && trig === nothing &&
               lin(u.args[1]) && iszero(coeff(expand(u.args[1]), x, 0))
            w = coeff(expand(u.args[1]), x, 1)
            _isreal(w, A) === true || return nothing
            trig = (u.name, w)
        else
            R *= u^q
        end
    end
    (ω === nothing && trig === nothing) && return nothing
    Nm, D = numer_denom(cancel(R))
    (_ispoly_in(Nm, x) && _ispoly_in(D, x) && has(D, x)) || return nothing
    degree(Poly{Sym}(expand(D), [x]), x) >= (has(Nm, x) ? degree(Poly{Sym}(expand(Nm), [x]), x) : 0) + 1 || return nothing
    # ∫ N/D e^(iwx) dx by residues, or nothing
    function J(w::Sym)
        sw = _signs(w, A)
        sw in (_POS, _NEG) || return nothing
        roots = try _solve_eq(D ~ 0, x) catch err; err isa ArgumentError || rethrow(); return nothing end
        roots isa AbstractVector || return nothing
        dD = diff(D, x)
        acc = ZERO
        for z0 in roots
            im0 = _refine(expand(imag(z0)), A)
            si = _hassymbol(im0) ? _signs(im0, A) : (vi = N(im0); vi > 1e-12 ? _POS : vi < -1e-12 ? _NEG : _ZER)
            si in (_POS, _NEG) || return nothing          # a real pole, or undecided
            (si == _POS) == (sw == _POS) || continue
            d1 = subs(dD, x => z0)
            iszero(simplify(d1)) && return nothing        # a multiple pole
            acc += subs(Nm, x => z0) * exp(IM * w * z0) / d1
        end
        (sw == _POS ? 2PI * IM : -2PI * IM) * acc
    end
    v = if ω !== nothing
        J(ω)
    else
        nm, w = trig
        jp, jm = J(w), J(-w)
        (jp === nothing || jm === nothing) && return nothing
        nm === :cos ? (jp + jm) / 2 : (jp - jm) / (2IM)
    end
    v === nothing && return nothing
    r = simplify(v; assume = A)
    if has(r, IM)
        r2 = simplify(rewrite(r, cos); assume = A)
        _nodes(r2) <= _nodes(r) && (r = r2)
    end
    r
end

# Gaussian integrals, for a > 0 (decided by cases): ∫ℝ e^(-ax² + bx + c) dx =
# √(π/a) e^(b²/4a + c), and with b = 0, ∫₀^∞ xⁿ e^(-ax²) dx = Γ((n+1)/2)/(2a^((n+1)/2))
# (over ℝ twice that for even n, 0 for odd n). SymPy #28485.
function _gaussian_definite(f::Sym, x::Sym, lo::Sym, hi::Sym, A::Assumptions)::Union{Nothing,Sym}
    whole = _isinfpt(lo) && _infsign(lo) < 0 && _isinfpt(hi) && _infsign(hi) > 0
    half = iszero(lo) && _isinfpt(hi) && _infsign(hi) > 0
    (whole || half) || return nothing
    fs = f.kind == MUL ? [(u, q) for (u, q) in zip(f.args, f.exps)] : f.kind == POW ? [(f.args[1], f.args[2])] : [(f, ONE)]
    c = f.kind == MUL ? Sym(f.num) : ONE
    n, Q = 0, nothing
    trig = nothing                     # (:cos or :sin, k, φ) for a factor cos(kx + φ), sin(kx + φ)
    for (u, q) in fs
        if !has(u, x) && !has(q, x)
            c *= u^q
        elseif _eq(u, x) && q.kind == NUMBER && _isint(q.num) && q.num >= N0
            n += _toint(q.num)
        elseif trig === nothing && whole && u.kind == FN && u.name in (:cos, :sin) && _isone(q) &&
               _ispoly_in(u.args[1], x) && degree(Poly{Sym}(expand(u.args[1]), [x]), x) == 1
            trig = (u.name, coeff(expand(u.args[1]), x, 1), coeff(expand(u.args[1]), x, 0))
        elseif u === E && Q === nothing && _ispoly_in(q, x) && degree(Poly{Sym}(expand(q), [x]), x) == 2
            Q = expand(q)
        else
            return nothing
        end
    end
    Q === nothing && return nothing
    # cos(kx + φ) e^Q, sin(kx + φ) e^Q: through e^(±i(kx + φ)), two Gaussians, over the
    # line (∫ cos(x) e^(-x²/(2σ²)) = √(2π) σ e^(-σ²/2); SymPy #14573)
    if trig !== nothing
        (n == 0 && whole) || return nothing
        nm, k, φ = trig
        Q1 = Q
        g(s) = _gaussian_definite(exp(Q1 + s * IM * k * x), x, lo, hi, A)
        gp, gm = g(1), g(-1)
        (gp isa Sym && gm isa Sym) || return nothing
        v = nm === :cos ? (exp(IM * φ) * gp + exp(-IM * φ) * gm) / 2 : (exp(IM * φ) * gp - exp(-IM * φ) * gm) / (2IM)
        r = simplify(c * v; assume = A)
        # (e^(±i) pairs as cos and sin: √π sin(1)/e, not -i(√π e^(i - 1) - …)/2)
        if has(r, IM)
            r2 = simplify(rewrite(r, cos); assume = A)
            has(r2, IM) || (r = r2)
        end
        return r
    end
    a, b, c0 = -coeff(Q, x, 2), coeff(Q, x, 1), coeff(Q, x, 0)
    c *= exp(c0)
    # a complex a: convergent for Re a > 0 (and, for n = 0, Re a = 0, a ≠ 0: Fresnel), with
    # the same formulas on the principal branch; ∫₀^∞ e^(-(1 - i)x²) was ∞ (SymPy #15292)
    if _isreal(a, A) !== true
        # (refined: real(i t) is 0 for a real t; e^(-i t k²) with t > 0; SymPy #6123)
        ra = expand(_refine(real(a), A))
        conv = _holds(Relation(:gt, ra, ZERO), A) === true ||
               (n == 0 && iszero(ra) && _holds(Relation(:ne, a, ZERO), A) === true)
        conv || return nothing
    elseif !_decide(Relation(:gt, a, ZERO), A)          # a ≤ 0: the integrand does not decay
        (_isreal(b, A) === true && _isreal(c, A) === true) ||
            throw(ArgumentError("integrate: $f diverges for $a ≤ 0"))
        sg = _signs(c, A)
        sg == _POS && return Sym(Inf)
        sg == _NEG && return Sym(-Inf)
        throw(ArgumentError("integrate: $f diverges for $a ≤ 0"))
    end
    if iszero(b)
        g = _gamma_exact(Sym((n + 1) // 2)) / (2 * a^Sym((n + 1) // 2))
        half && return c * g
        return isodd(n) ? ZERO : 2c * g
    end
    (whole && n == 0) || return nothing
    c * sqrt(PI / a) * exp(b^2 / (4a))
end

# Γ(a) for a rational a > 0: exact at integers and half-integers, else gamma(a)
function _gamma_exact(a::Sym)
    n = a.num
    if _isint(n)
        return Sym(factorial(big(_toint(n) - 1)))
    elseif _isint(n + n)
        m = _toint(n - SymNumber(1 // 2))
        return Sym(factorial(big(2m)) // (big(4)^m * factorial(big(m)))) * sqrt(PI)
    end
    apply_function(:gamma, Sym[a])
end

# a value without symbols simplified, where that makes it smaller (radicals from the
# ends, as 12√2/(160 - 112√2) - …, to 1 - √2/2)
function _tidy_constant(v)
    (v isa Sym && !_hassymbol(v) && v.kind != NUMBER) || return v
    s = try simplify(v) catch; return v end
    _nodes(s) < _nodes(v) ? s : v
end

# an iterated integral whose inner integral has cases: over (x, a, b), x is between a and
# b, so a case that needs x outside, or at one point (x = 0), drops out. A case whose
# conditions on x hold throughout is integrated with its other conditions (on parameters)
# assumed; the answer is a Cases when such conditions are left. Conditions on x that hold
# on part of the interval only are an error.
function _definite_integral(cs::Cases, xab::Tuple, assume, antider; principal_value::Bool = false)
    length(xab) == 3 || throw(ArgumentError("integrate: give the limits as (x, a, b)"))
    x, lo, hi = Sym(xab[1]), _endpoint(xab[2]), _endpoint(xab[3])
    A0 = let A = _assumptions(assume)
        A === nothing ? Assumptions() : A
    end
    Ax = A0
    up = try _less(lo, hi, A0) catch err; err isa _NeedDecision || rethrow(); nothing end
    if up !== nothing
        a, b = up ? (lo, hi) : (hi, lo)
        _isinfpt(a) || (Ax = something(_with_fact(Ax, Relation(:gt, x, a)), Ax))
        _isinfpt(b) || (Ax = something(_with_fact(Ax, Relation(:lt, x, b)), Ax))
    end
    # cases on x ⋈ c, c strictly inside: the interval split at c, the pieces added
    if up !== nothing
        a, b = up ? (lo, hi) : (hi, lo)
        cuts = Sym[]
        for (conds, _) in cs, c in conds
            p = _fact_point(c, x)
            (p === nothing || any(q -> _eq(q, p), cuts)) && continue
            inside = try _less(a, p, A0) && _less(p, b, A0) catch err; err isa _NeedDecision || rethrow(); false end
            inside && _insert_sorted!(cuts, p, A0)
        end
        if !isempty(cuts)
            pts = [a; cuts; b]
            parts = [_definite_integral(cs, (x, pts[i], pts[i + 1]), A0, antider; principal_value) for i in 1:(length(pts) - 1)]
            all(v -> v isa Sym, parts) || throw(ArgumentError("integrate: the inner integral's cases split the interval of $x"))
            v = sum(parts)
            return up ? v : -v
        end
    end
    out = Pair{Vector{Any},Any}[]
    Ax1 = Ax
    for (conds, v) in cs
        onx = [c for c in conds if _fact_has(c, x)]
        rest = Any[c for c in conds if !_fact_has(c, x)]
        any(c -> c isa Relation && c.op === :eq, onx) && continue
        hold = [_fact_holds(c, Ax1) for c in onx]
        any(h -> h === false, hold) && continue
        all(h -> h === true, hold) || throw(ArgumentError(
            "integrate: the inner integral's cases ($(_condsstring(onx))) split the interval of $x"))
        B = isempty(rest) ? A0 : _with_fact(A0, rest)
        B === nothing && continue
        v isa Exception && throw(v)
        push!(out, rest => _definite_integral(v, xab, B, antider; principal_value))
    end
    isempty(out) && throw(ArgumentError("integrate: no case of the inner integral holds for $x between $lo and $hi"))
    length(out) == 1 && isempty(out[1].first) && return out[1].second
    T = typejoin(map(c -> typeof(c.second), out)...)
    Cases{T}(out)
end
# c for a condition x ⋈ c (or c ⋈ x), c free of x; else nothing
function _fact_point(c, x::Sym)
    c isa _NotFact && return _fact_point(c.f, x)
    c isa Relation || return nothing
    _eq(c.lhs, x) && !has(c.rhs, x) && return c.rhs
    _eq(c.rhs, x) && !has(c.lhs, x) && return c.lhs
    nothing
end
_fact_holds(c, A) = c isa _NotFact ? (h = _fact_holds(c.f, A); h === nothing ? nothing : !h) : _holds(c, A)


function _sift_deltas(f::Sym, x::Sym)
    f.kind == MUL || return nothing
    ds = [i for i in eachindex(f.args) if f.args[i].kind == FN && f.args[i].name === :dirac &&
          length(f.args[i].args) == 1 && has(f.args[i], x) && _isone(f.exps[i])]
    length(ds) >= 2 || return nothing
    for i in ds
        u = expand(f.args[i].args[1])
        c = subs(u, x => ZERO)
        m = expand(subs(u, x => ONE) - c)
        (m.kind == NUMBER && isexact(m.num) && !iszero(m.num) && iszero(expand(u - m * x - c))) || continue
        a = expand(-c / m)
        rest = f / f.args[i]
        return subs(rest, x => a) / abs(m)
    end
    nothing
end

function _definite(f::Sym, x::Sym, lo::Sym, hi::Sym, antider, A::Assumptions, pv::Bool = false)
    _eq(lo, hi) && return ZERO
    # piecewise conditions free of x (b ≤ 1/2 in ∫ piecewise((a ≤ 1/2, b ≤ 1/2) => 1) da):
    # decided by cases on the parameters, then the pieces in x (SymPy #22023)
    if _hasfn(f, :piecewise)
        f = _replace_walk(f) do t
            (t.kind == FN && haskey(_COND_RELS, t.name) && !has(t, x) && _hassymbol(t)) || return nothing
            _decide(_relation_of(t), A) ? ONE : ZERO
        end
    end
    has(f, x) || return _ordered_length(f, lo, hi, A)
    v = _definite_by_pieces(f, x, lo, hi, antider, A, pv)
    v === nothing || return v
    v = _definite_param_pieces(f, x, lo, hi, antider, A, pv)
    v === nothing || return v
    v = _definite_whole_periods(f, x, lo, hi, antider, A, pv)
    v === nothing || return v
    # over (-a, a), finite: the odd terms, continuous there, integrate to 0 (x³cos(x/2)
    # √(4 - x²), which has no elementary antiderivative; SymPy #23246)
    if !_isinfpt(lo) && !_isinfpt(hi) && iszero(expand(lo + hi)) && !_eq(lo, hi)
        g = _drop_odd_terms(f, x, lo, hi)
        g === nothing || return iszero(g) ? ZERO : _definite(g, x, lo, hi, antider, A, pv)
    end
    # over the whole line: an odd f continuous there whose integral converges absolutely,
    # |f| ≤ C/x² far out (e^(-x²) sin x, sin x/(1 + x²); SymPy #21091)
    if _isinfpt(lo) && _isinfpt(hi) && _infsign(lo) < 0 && _infsign(hi) > 0 &&
       iszero(expand(subs(f, x => -x) + f)) && isempty(_singular_points(f, x, lo, hi)) && _abs_convergent_at_inf(f, x, A)
        return ZERO
    end
    S = _singular_points(f, x, lo, hi)
    F = _antiderivative(antider, f, x, A; numeric = true)
    # an antiderivative known only numerically that has an expression valid on the
    # interval (RischIntegrate's ₂F₁ terms, where their radicand is positive): that, so
    # the ends may be infinite (SymPy #24879)
    if !(F isa Sym) && _SYMBOLIC_ON[] !== nothing
        G = _SYMBOLIC_ON[](F, x, lo, hi)
        G isa Sym && (F = G)
    end
    # F may jump where f is smooth: 2atan(√(A²-1) tan(t/2)/(A-1))/√(A²-1) for 1/(A - cos t)
    # at t = π (#26283); split there too (a point where F is continuous changes nothing)
    if F isa Sym
        J, located = _jump_points(F, x, lo, hi)
        S = _same_points(vcat(S, J, _ON_PATH[] ? _path_cut_points(F, x, lo, hi) : Sym[]))
        # (no value rather than F(b) - F(a) from an F that is no antiderivative on [lo, hi])
        c = _sampled_check(F, f, x, lo, hi, S, !located)
        c === :branch && throw(ArgumentError(
            "integrate: the antiderivative of $f does not match it on the interval (a branch cut)"))
        c === :jump && throw(ArgumentError(
            "integrate: the antiderivative of $f jumps on the interval at points that cannot be located"))
    end
    if isempty(S) && !_isinfpt(lo) && !_isinfpt(hi)
        F isa Sym || return _numeric_difference(F, f, lo, hi)
        return _sum_values([(1, _endvalue(F, x, hi, :-, A)), (-1, _endvalue(F, x, lo, :+, A))], A)
    end
    # in increasing order: ∫ₐᵇ = -∫ᵇₐ
    if _less(hi, lo, A)
        v = _definite(f, x, hi, lo, antider, A, pv)
        return v isa Sym ? -v : v
    end
    inside = Sym[]
    sing = Set{Sym}()                        # the singular points among the ends too
    for s in S
        (_eq(s, lo) || _eq(s, hi)) && (push!(sing, s); continue)
        # c√u with u ≤ 0 in real parameters, nonzero generically: not on the line (±√(-a²)
        # of 1/(x² + a²) was compared with the ends, an impossible case √(-a²) = 1 whose
        # limits divided by zero; SymPy #2537)
        _hassymbol(s) && _nonreal_point(s, A) && continue
        # a parametric point equal to an end by the facts (d/k = 1 in a case of ∫₀¹ 1/(d - kx)):
        # that end singular, its value a one-sided limit (it was F(1) - F(0) with log 0
        # in it, iπ/2 + ∞ where the integral is +∞; SymPy #9753)
        if _hassymbol(s)
            e = findfirst(t -> !_isinfpt(t) && _decide_pt(:eq, s, t, A) === true, (lo, hi))
            if e !== nothing                         # (the end written as the point itself)
                e == 1 ? (lo = s) : (hi = s)
                push!(sing, s)
                continue
            end
        end
        # a parametric point is compared with a finite end, which reduces to facts about
        # the parameters (√(-a) > 0 is a < 0); with both ends infinite, its reality
        (!_hassymbol(s) || (_isinfpt(lo) && _isinfpt(hi))) && !_isreal_point(s, A) && continue
        # a point k acos(u) + m: real for u² ≤ 1 (cos x = -C: SymPy #23613)
        ac = _hassymbol(s) ? _acos_affine(s) : nothing
        ac === nothing || _decide(Relation(:le, ac[1]^2, ONE), A) || continue
        (_isinfpt(lo) || _decide_pt(:gt, s, lo, A)) && (_isinfpt(hi) || _decide_pt(:lt, s, hi, A)) || continue
        any(t -> _eq(t, s), inside) || _insert_sorted!(inside, s, A)
    end
    union!(sing, inside)
    if !(F isa Sym)
        (_isinfpt(lo) || _isinfpt(hi)) && throw(ArgumentError(
            "integrate: the antiderivative of $f is known only numerically, which does not reach ±∞"))
        isempty(sing) || throw(ArgumentError(
            "integrate: the antiderivative of $f is known only numerically, and $f is singular on the interval"))
        return _numeric_difference(F, f, lo, hi)
    end
    # a simple pole inside, (x - s) f tending to a nonzero number: no integral, only a
    # principal value (F's two sides there can look equal: atan(±i) for 1/(C + cos x),
    # |C| < 1, came out 0; SymPy #23613)
    if !pv
        for s in inside
            _simple_pole(f, x, s, A) && throw(ArgumentError(
                "integrate: the integral does not converge: $f has a pole at $x = $s inside the interval"))
        end
    end
    # (new bindings: a reassigned capture is boxed)
    let F = F, f = f, lo = lo, hi = hi
        terms = Tuple{Int,Sym}[]
        for s in inside                                  # F(s⁻) - F(s⁺)
            l, r = () -> _endvalue(F, x, s, :-, A, true), () -> _endvalue(F, x, s, :+, A, true)
            append!(terms, pv ? _pv_terms(l, r, () -> _pv_limit(F, x, s, A)) : [(1, l()), (-1, r())])
        end
        h, l = () -> _endvalue_div(F, f, x, hi, :-, A, hi in sing), () -> _endvalue_div(F, f, x, lo, :+, A, lo in sing)
        append!(terms, pv && _isinfpt(lo) && _isinfpt(hi) ? _pv_terms(h, l, () -> _pv_limit(F, x, nothing, A)) :
                       [(1, h()), (-1, l())])
        _sum_values(terms, A)
    end
end

# the terms for a principal value: the one-sided values left() - right() when both are
# finite, else the single symmetric limit both()
function _pv_terms(left, right, both)
    lr = try
        (left(), right())
    catch err
        err isa ArgumentError || rethrow()
        nothing
    end
    lr !== nothing && !any(_isinfpt, lr) && return [(1, lr[1]), (-1, lr[2])]
    [(1, both())]
end

# lim_{ε→0⁺} F(s - ε) - F(s + ε), or for s = nothing lim_{R→∞} F(R) - F(-R)
function _pv_limit(F::Sym, x::Sym, s, A)
    t = _PV_VAR
    D, p, dir = s === nothing ? (subs(F, x => t) - subs(F, x => -t), Sym(Inf), :-) :
                                (subs(F, x => s - t) - subs(F, x => s + t), ZERO, :+)
    D = simplify(D; assume = A)       # the limit code may not see a hidden zero
    try
        _onesided(D, t, p, dir, A)
    catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("integrate: the principal value does not exist " *
                            (s === nothing ? "at ±∞" : "at $x = $s")))
    end
end
const _PV_VAR = Sym(:_definite_pv)

# ∫ c dx for c free of x
function _ordered_length(c::Sym, lo::Sym, hi::Sym, A)
    (_isinfpt(lo) || _isinfpt(hi)) || return c * (hi - lo)
    iszero(c) && return ZERO
    s = (_isinfpt(hi) ? _infsign(hi) : 0) - (_isinfpt(lo) ? _infsign(lo) : 0)
    s == 0 && throw(ArgumentError("integrate: the limits are both $(lo)"))
    _decide(Relation(:gt, c, ZERO), A) ? Sym(s * Inf) :
        _decide(Relation(:lt, c, ZERO), A) ? Sym(-s * Inf) : ZERO
end

# is the singular point s real (a numeric s by its value, else as decided)?
function _isreal_point(s::Sym, A)
    if !_hassymbol(s)
        v = try N(s) catch; return false end
        return v isa Real
    end
    r = _isreal(s, A)
    r === nothing ? _decide(Membership(s, NumberSet(_RR), false), A) : r
end

# s = c√u (c a number) with u ≤ 0 and u ≠ 0 for generic parameters: not real
function _nonreal_point(s::Sym, A)
    e = s
    if e.kind == MUL && length(e.args) == 1 && e.exps[1] == HALF
        e = e.args[1]
    elseif e.kind == POW && e.args[2] == HALF
        e = e.args[1]
    else
        return false
    end
    _hassymbol(e) && _holds(Relation(:le, e, ZERO), A) === true && _pnz(e, A)
end

# p < q, the points finite or ±∞
function _less(p::Sym, q::Sym, A)
    _isinfpt(p) && return _infsign(p) < 0 && !(_isinfpt(q) && _infsign(q) < 0)
    _isinfpt(q) && return _infsign(q) > 0
    _decide_pt(:lt, p, q, A)
end

# s = k acos(u) + m, k and m numbers, u with parameters: (u, k, m), or nothing
function _acos_affine(s::Sym)
    as = Sym[]
    _replace_walk(s) do t
        t.kind == FN && t.name === :acos && length(t.args) == 1 && _hassymbol(t.args[1]) &&
            !any(b -> _eq(b, t), as) && push!(as, t)
        nothing
    end
    length(as) == 1 || return nothing
    a = only(as)
    k = expand(subs(s, a => ONE) - subs(s, a => ZERO))
    m = expand(subs(s, a => ZERO))
    (k.kind == NUMBER && !iszero(k.num) && !_hassymbol(m) && iszero(expand(s - k * a - m))) || return nothing
    a.args[1], k, m
end

# p op q (op :lt or :gt) for p or q a point k acos(u) + m and the other a number: as a
# condition on u, acos taking its values in [0, π] (acos(u) > 0 is u < 1), rather than one
# on acos(u); else as it is
function _decide_pt(op::Symbol, p::Sym, q::Sym, A)
    r = _acos_relation(op, p, q)
    r isa Relation && _eq(r.lhs, p) && _eq(r.rhs, q) && (r = _sqrt_relation(op, p, q))
    r isa Bool ? r : _decide(r, A)
end

# s = k √u + m, k and m numbers, u with parameters: (u, k, m), or nothing
function _sqrt_affine(s::Sym)
    rs = Sym[]
    _replace_walk(s) do t
        t.kind == POW && _eq(t.args[2], HALF) && _hassymbol(t.args[1]) && !any(b -> _eq(b, t), rs) && push!(rs, t)
        nothing
    end
    length(rs) == 1 || return nothing
    r = only(rs)
    k = expand(subs(s, r => ONE) - subs(s, r => ZERO))
    m = expand(subs(s, r => ZERO))
    (k.kind == NUMBER && !iszero(k.num) && !_hassymbol(m) && iszero(expand(s - k * r - m))) || return nothing
    r.args[1], k, m
end

# p op q (op :lt, :gt or :eq) for points k √u + m as a condition on u, or true/false when
# √u ≥ 0 decides it; else the relation as it is (the √(-a) of ∫₀¹ 1/(x² + a): √(-a) ~ 0 is
# a ~ 0, √(-a) - 1 > 0 is a < -1). √u = c ⇔ u = c² for c ≥ 0 holds for any u; for < and
# >, √u is real (the points are checked to be real first), and √u < √v ⇔ u < v.
function _sqrt_relation(op::Symbol, p::Sym, q::Sym)
    rel = Relation(op, p, q)
    sa = _sqrt_affine(expand(p - q))
    if sa === nothing
        sp = _hassymbol(p) ? _sqrt_affine(p) : nothing
        sq = _hassymbol(q) ? _sqrt_affine(q) : nothing
        (sp === nothing || sq === nothing) && return rel
        (_eq(sp[2], sq[2]) && _eq(sp[3], sq[3])) || return rel
        op === :eq && return Relation(:eq, sp[1], sq[1])
        less = (op === :lt) == (sp[2].num > N0)                         # √u < √v
        return Relation(less ? :lt : :gt, sp[1], sq[1])
    end
    u, k, m = sa
    c = -m / k                                                         # d op 0 ⇔ √u op′ c
    t = try Float64(N(c)) catch; return rel end
    if op === :eq
        t < 0 && return false
        return _solved_for(Relation(:eq, expand(u - c^2), ZERO))
    end
    gt = (op === :gt) == (k.num > N0)
    if gt                                                              # √u > c
        t < 0 && return true
        return _solved_for(Relation(:gt, expand(u - c^2), ZERO))
    else                                                               # √u < c
        t <= 0 && return false
        return _solved_for(Relation(:lt, expand(u - c^2), ZERO))
    end
end

# p op q (op :lt, :gt or :eq) for points k acos(u) + m as a condition on u, or true/false
# when acos's range [0, π] decides it; else the relation as it is. The cases of a
# parametric integral then read as conditions on the parameters, and contradictions among
# them are seen: acos(1/a) > π/2 (a < 0) with acos(1/a) < acos(-1/a) (a > 0) was a case,
# whose limit at π/2 failed, of ∫₀^π 2/(1 - a²cos²x). For < and >, u is real in [-1, 1]
# (the points are checked to be real first); acos(u) = c ⇔ u = cos(c) holds for any u.
function _acos_relation(op::Symbol, p::Sym, q::Sym)
    rel = Relation(op, p, q)
    ac = _acos_affine(expand(p - q))
    if ac === nothing
        # k acos(u) + m against k acos(v) + m: acos decreasing, acos(u) < acos(v) ⇔ u > v
        ap = _hassymbol(p) ? _acos_affine(p) : nothing
        aq = _hassymbol(q) ? _acos_affine(q) : nothing
        (ap === nothing || aq === nothing) && return rel
        (_eq(ap[2], aq[2]) && _eq(ap[3], aq[3])) || return rel
        op === :eq && return Relation(:eq, ap[1], aq[1])
        less = (op === :lt) == (ap[2].num > N0)                         # acos(u) < acos(v)
        return Relation(less ? :gt : :lt, ap[1], aq[1])
    end
    u, k, m = ac
    t = try Float64(N(-m / k)) catch; return rel end                   # d op 0 ⇔ acos(u) op′ t
    if op === :eq
        (t < 0 || t > π) && return false
        return Relation(:eq, u, cos(-m / k))
    end
    gt = (op === :gt) == (k.num > N0)
    if gt                                                              # acos(u) > t
        t < 0 && return true
        t >= π && return false
        return Relation(:lt, u, cos(-m / k))
    else                                                               # acos(u) < t
        t <= 0 && return false
        t > π && return true
        return Relation(:gt, u, cos(-m / k))
    end
end

function _insert_sorted!(v::Vector{Sym}, s::Sym, A)
    i = findfirst(t -> _decide_pt(:lt, s, t, A), v)
    i === nothing ? push!(v, s) : insert!(v, i, s)
end

# simplified under the assumptions: limits must see that a/√(-a) + √(-a) is 0. With
# numeric = true, an antiderivative known only numerically (a callable, as RischIntegrate's
# root sums and ₂F₁ terms) is returned as it is.
function _antiderivative(antider, f::Sym, x::Sym, A; numeric::Bool = false)
    F = antider(f, x, A)
    # with parameters, an antiderivative known only numerically (a root sum the assumptions
    # left unexpanded, Σ_{α² = 1/(1 - a²)} for 0 < a < 1/2) cannot be evaluated: the generic
    # form instead, valid as an antiderivative whatever the parameters (atan's, here)
    if !(F isa Sym) && any(s -> !_eq(s, x), free_symbols(f)) && A !== nothing
        G = try antider(f, x, nothing) catch err; err isa InterruptException && rethrow(); nothing end
        G isa Sym && (F = G)
    end
    numeric && !(F isa Sym) && applicable(F, 0.0) && return F
    (F isa Sym && !_hasfn(F, :Integral)) || throw(ArgumentError("integrate: no antiderivative found for $f"))
    _hassymbol(F - x) || return F
    # (a large antiderivative only refined: simplify's factor of the Borwein integrals'
    # 64 Si/Ci terms ran for minutes, while their limits take a second; RischIntegrate #130)
    _nodes(F) > 500 ? _refine(F, A) : simplify(F; assume = A)
end

# set by _init_symj (specialfunctions.jl): (F, x, lo, hi) -> an expression for the numeric
# antiderivative F valid on (lo, hi), or nothing
const _SYMBOLIC_ON = Ref{Any}(nothing)

# F(hi) - F(lo), a float, for an antiderivative F known only numerically and continuous on
# [lo, hi] (no singular points there); the ends must be numbers
function _numeric_difference(F, f::Sym, lo::Sym, hi::Sym)
    (_hassymbol(lo) || _hassymbol(hi)) && throw(ArgumentError(
        "integrate: the antiderivative of $f is known only numerically; the limits must be numbers"))
    Sym(Float64(real(F(N(hi)) - F(N(lo)))))
end

# F at p from the side dir: its value, or its one-sided limit where that is needed
function _endvalue(F::Sym, x::Sym, p::Sym, dir::Symbol, A, singular::Bool = false)
    G = _hyp_endpoint(F, x, p, dir, A)            # ₂F₁ terms by their values at p
    G === nothing || (F = G)
    if !singular && !_isinfpt(p)
        v = try subs(F, x => p) catch err; _isdivzero(err) || rethrow(); nothing end
        # (a piecewise F at a parametric end, as ∫|x| at a/b, its case decided if A can;
        # 0^x with x > 0 is 0)
        v !== nothing && (_hasfn(v, :piecewise) || _has_zero_power(v)) && (v = refine(v; assume = A))
        if v !== nothing && !_has_zero_power(v) && _finite_value(v)
            # (on a complex path a complex value may be on the other side of a cut from
            # the path: the limit along it, where that can be found)
            (_ON_PATH[] && has(v, IM)) || return v
            L = try _onesided(F, x, p, dir, A) catch err; err isa InterruptException && rethrow(); nothing end
            return L isa Sym && _finite_value(L) ? L : v
        end
    end
    _onesided(F, x, p, dir, A)
end

# F's value at the end p, or ±∞ where the end is singular, F's limit is infinite in a
# complex direction (a log of a negative argument, log(x - d/k) left of d/k) and f itself
# tends to a real ±∞: the integral diverges with f's sign there (SymPy #9753)
function _endvalue_div(F::Sym, f::Sym, x::Sym, p::Sym, dir::Symbol, A, singular::Bool)
    try
        _endvalue(F, x, p, dir, A, singular)
    catch err
        (singular && err isa ArgumentError && occursin("complex plane", err.msg)) || rethrow()
        L = try _onesided(f, x, p, dir, A) catch; rethrow(err) end
        (L isa Sym && _isinfpt(L)) || rethrow(err)
        Sym((dir === :- ? 1 : -1) * _infsign(L) * Inf)
    end
end

_has_zero_power(e::Sym) = (e.kind == POW && iszero(e.args[1])) ||
    (e.kind == MUL && any(iszero, e.args)) || any(_has_zero_power, e.args) ||
    (e.kind == MUL && any(_has_zero_power, e.exps))

# F with each ₂F₁(a, b; c; u) whose argument tends to u₀ at p (from the side dir)
# replaced by its value there: by continuity for |u₀| < 1, and by Gauss's sum
# Γ(c)Γ(c-a-b)/(Γ(c-a)Γ(c-b)) for u₀ = 1 when c - a - b > 0 (Abel's theorem). The limit
# code does not know ₂F₁, which made ∫₀¹ z^(x-1)(1-z)^(y-1) dz "divergent" (SymPy
# #26477, #26068). Only valid at p; nothing when F has no such term to replace.
function _hyp_endpoint(F::Sym, x::Sym, p::Sym, dir::Symbol, A)
    _hasfn(F, :_₂F₁) || return nothing
    x0 = _isinfpt(p) ? Float64(p.num) : p
    changed = Ref(false)
    G = _replace_walk(F) do t
        (t.kind == FN && t.name === :_₂F₁ && length(t.args) == 4 && has(t.args[4], x)) || return nothing
        a, b, c, u = t.args
        any(q -> has(q, x), (a, b, c)) && return nothing
        u0 = _limit_or(u, x, x0, dir, A)
        u0 isa Sym && !_isinfpt(u0) || return nothing
        if iszero(u0)
            changed[] = true
            return ONE
        elseif iszero(expand(u0 - 1))
            d = expand(c - a - b)
            _decide(Relation(:gt, d, ZERO), A) || return nothing
            changed[] = true
            Γ(w) = apply_function(:gamma, Sym[w])
            return Γ(c) * Γ(d) / (Γ(expand(c - a)) * Γ(expand(c - b)))
        end
        w = _hassymbol(u0) ? nothing : (try N(u0) catch; nothing end)
        (w isa Number && abs(w) < 1) || return nothing
        changed[] = true
        apply_function(:_₂F₁, Sym[a, b, c, u0])
    end
    changed[] ? G : nothing
end


function _onesided(F::Sym, x::Sym, p::Sym, dir::Symbol, A)
    x0 = _isinfpt(p) ? Float64(p.num) : p
    fail = Ref{Any}(nothing)
    L = _limit_or(F, x, x0, dir, A, fail)
    if L === nothing
        Gc = _neglogs(F, x, p, dir)          # log(u) with u < 0 near p: log(-u) + iπ
        if Gc !== nothing
            vs = [k => _limit_or(g, x, x0, dir, A) for (k, g) in Gc]
            if all(v -> v.second isa Sym, vs)
                if all(v -> !_isinfpt(v.second), vs)
                    L = _tidy_constant(sum(k * v for (k, v) in vs; init = ZERO))
                elseif count(v -> _isinfpt(v.second), vs) == 1 &&
                       (iv = findfirst(v -> _isinfpt(v.second), vs); isone(vs[iv].first))
                    # the real part infinite, the constants iπ beside it finite: ∫₁³
                    # dx/(x - 3), log(x - 3) = log(3 - x) + iπ, is -∞ (SymPy #23337)
                    L = vs[iv].second
                end
            end
        end
    end
    if L === nothing
        # a limit the limit code could not take (an unsupported function) is no proof
        # of divergence
        # (a limit the code could not take, an unsupported function or an undecided
        # sign, is no proof of divergence: only a limit that does not exist is)
        e = fail[]
        e isa GruntzError && e.kind !== :nolimit && throw(ArgumentError(
            "integrate: cannot find the limit of the antiderivative $F at $x = $p ($(sprint(showerror, e)))"))
        throw(ArgumentError("integrate: the integral does not converge: the antiderivative $F has no limit at $x = $p"))
    end
    L
end

# the limit, or nothing (the error, if one was the cause, left in fail[])
function _limit_or(F, x, x0, dir, A, fail = Ref{Any}(nothing); depth::Int = 0)
    L = try
        limit(F, x => x0; dir = dir === :+ ? :+ : :-, assume = A)
    catch err
        err isa Union{GruntzError,ArgumentError,DomainError} || rethrow()
        # a sign the limit could not split on: decided here, a case for each sign of a
        # parameter whose sign is open (e^(-ax) sin x at ∞ with a ≠ 0; SymPy #21054)
        if err isa GruntzError && err.kind === :fail && depth < 2 && A isa Assumptions
            ps = [p for p in free_symbols(Sym(F)) if !_eq(p, x) && !_eq(p, _MARK_IPI) &&
                  (m = _signs(p, A); m === nothing || (m != _POS && m != _NEG))]
            if !isempty(ps)
                p = first(ps)
                pos = _decide(Relation(:gt, p, ZERO), A)
                A2 = _with_fact(A, Relation(pos ? :gt : :le, p, ZERO))
                A2 === nothing || return _limit_or(F, x, x0, dir, A2, fail; depth = depth + 1)
            end
        end
        fail[] = err
        return nothing
    end
    L isa Cases || return L
    for (conds, v) in L                     # the case the assumptions (or a decision) give
        all(c -> c isa _NotFact ? !_decide(c.f, A) : _decide(c, A), conds) || continue
        return v isa Exception ? nothing : v
    end
    nothing
end

# F near p on the side dir with log(u), u real and negative there, written log(-u) + iπ:
# its terms grouped as k => g, k a constant (1, iπ, (iπ)², e^(iπa)) and g real near p, so
# F = Σ k g; nothing when there is no such log or the side cannot be tested numerically
function _neglogs(F::Sym, x::Sym, p::Sym, dir::Symbol)
    q = _isinfpt(p) ? (_infsign(p) > 0 ? 1e8 : -1e8) :
        (_hassymbol(p) ? nothing : (v = N(p); v isa Real ? v + (dir === :+ ? 1e-8 : -1e-8) * max(1, abs(v)) : nothing))
    q === nothing && return nothing
    changed = Ref(false)
    G = _replace_walk(F) do t
        (t.kind == FN && t.name === :log && length(t.args) == 1) || return nothing
        u = t.args[1]
        w = try N(subs(u, x => q)) catch; return nothing end
        (w isa Real && w < 0) || return nothing
        changed[] = true
        log(-u) + _MARK_IPI
    end
    changed[] || return nothing
    # G's terms grouped by a constant factor: a term linear in the mark, t₀ + c·mark, is
    # t₀ (factor 1) and c (factor iπ); one with the mark in an exponent, t ∝ e^(a·mark), is
    # t at mark = 0 with factor e^(iπa)
    G = expand(G)
    groups = Dict{Sym,Sym}()
    put!(k, t) = (groups[k] = get(groups, k, ZERO) + t)
    terms = G.kind == ADD ? [Sym(c) * t for (c, t) in zip(G.coefs, G.args)] : [G]
    G.kind == ADD && put!(ONE, Sym(G.num))
    for t in terms
        has(t, _MARK_IPI) || (put!(ONE, t); continue)
        cs = _mark_poly(t)
        if cs !== nothing
            for (j, c) in enumerate(cs)
                put!((IM * PI)^(j - 1), c)
            end
        else
            t0, c = subs(t, _MARK_IPI => ZERO), diff(t, _MARK_IPI)
            a = cancel(c / t)
            (has(a, x) || has(a, _MARK_IPI)) && return nothing
            put!(exp(a * IM * PI), t0)
        end
    end
    [k => g for (k, g) in groups if !iszero(g)]
end
const _MARK_IPI = Sym(:_definite_ipi)

# t as a polynomial in the mark (log(u)^2 gives its square): the coefficients c₀, c₁, …,
# or nothing
function _mark_poly(t::Sym)
    cs, d, f = Sym[], t, 1
    for j in 0:4
        push!(cs, subs(d, _MARK_IPI => ZERO) / f)
        d = diff(d, _MARK_IPI)
        f *= j + 1
        iszero(d) && return iszero(expand(t - sum(c * _MARK_IPI^(i - 1) for (i, c) in enumerate(cs)))) ? cs : nothing
    end
    nothing
end

# Frullani: ∫₀^∞ (f(ax) - f(bx))/x dx = (f(0) - f(∞)) log(b/a), a, b > 0, for f continuous
# on [0, ∞) with finite limits; f among functions that are (atan, tanh, erf, e^(-t))
# (∫₀^∞ (atan 4x - atan 2x)/x = π log(2)/2; SymPy #17058). nothing otherwise.
const _FRULLANI_FNS = (:atan, :tanh, :erf, :exp)
function _frullani(g::Sym, x::Sym)::Union{Nothing,Sym}
    h = expand(g * x)
    (h.kind == ADD && iszero(h.num) && length(h.args) == 2) || return nothing
    c1, c2 = h.coefs
    c1 == -c2 || return nothing
    ks, name = Sym[], nothing
    for t in h.args
        if t.kind == POW && t.args[1] === E
            name === nothing || name === :exp || return nothing
            name, u = :exp, t.args[2]
        elseif t.kind == FN && length(t.args) == 1 && t.name in _FRULLANI_FNS
            name === nothing || name === t.name || return nothing
            name, u = t.name, t.args[1]
        else
            return nothing
        end
        k = cancel(u / x)
        (k.kind == NUMBER && isexact(k.num)) || return nothing
        name === :exp ? (k.num < N0 || return nothing) : (k.num > N0 || return nothing)
        push!(ks, name === :exp ? -k : k)
    end
    nm = name
    f(t) = nm === :exp ? exp(-t) : apply_function(nm, Sym[t])
    tt = Sym(:_frullani_t)
    f0 = subs(f(tt), tt => ZERO)
    finf = try limit(f(tt), tt => Inf) catch; return nothing end
    (_isinfpt(finf) || _hassymbol(finf)) && return nothing
    a, b = ks[1], ks[2]                                 # c1 (f(a x) - f(b x))
    simplify(Sym(c1) * (f0 - finf) * log(b / a))
end

# Σ cᵢ vᵢ, the vᵢ finite or ±∞
function _sum_values(terms, A::Assumptions)
    fin, infs = ZERO, Int[]
    for (c, v) in terms
        if _isinfpt(v)
            push!(infs, c * _infsign(v))
        else
            fin += c * v
        end
    end
    if !isempty(infs)
        all(==(infs[1]), infs) || throw(ArgumentError("integrate: the integral does not converge (∞ - ∞)"))
        return Sym(infs[1] * Inf)
    end
    fin = _neglog_consts(fin, A)
    if _hassymbol(fin)
        # the iπ terms log(-u) + iπ brought in, cancelling between the ends, collected
        # ((iπ + log(w))/(2√(-a)) - iπ/(2√(-a)) was left so for ∫₀¹ 1/(x² + a), a < -1)
        if has(fin, IM)
            e = expand(fin)
            !has(e, IM) && _nodes(e) <= _nodes(fin) && return e
        end
        return fin
    end
    s = simplify(fin)
    _nodes(s) <= _nodes(fin) ? s : fin
end

# log(u) for u negative (a number, or known from the assumptions) written log(-u) + iπ
# (the principal value), so the imaginary parts of the two ends cancel
_neglog_consts(v::Sym, A::Assumptions) = _replace_walk(v) do t
    (t.kind == FN && t.name === :log && length(t.args) == 1) || return nothing
    u = t.args[1]
    neg = u.kind == NUMBER ? u.num < N0 : _hassymbol(u) && _signs(u, A) == _NEG
    neg ? log(expand(-u)) + IM * PI : nothing
end

## singular points of the integrand

# the real points in [lo, hi] where f is singular: zeros of the bases of negative powers,
# of logarithms' arguments, of cos (tan, sec) and sin (cot, csc), of sinh (coth, csch)
function _singular_points(f::Sym, x::Sym, lo::Sym, hi::Sym)
    zs = Sym[]
    _zero_sets!(zs, f, x)
    pts = Sym[]
    for z in unique(zs)
        append!(pts, _zeros_in(z, x, lo, hi))
    end
    unique(pts)
end

# (for _total_derivative) the unknown functions of x in t pushed to us
function _total_derivative_walk!(us, x::Sym, t::Sym)
    if t.kind == FN && t.name !== :Derivative && !haskey(FUNCTION_RULES, t.name) && has(t, x)
        any(o -> _eq(o, t), us) || push!(us, t)
        return
    end
    foreach(a -> _total_derivative_walk!(us, x, a), t.args)
    t.kind == MUL && foreach(a -> _total_derivative_walk!(us, x, a), t.exps)
end

# P with P' = Σ cᵢ gᵢ for the held terms, P a product of powers of the unknown functions of x
# in them (f'g + fg' = (fg)'; SymPy #6958); nothing otherwise
function _total_derivative(held, x::Sym)
    length(held) >= 2 || return nothing
    S = _add_many(Sym[c * g for (c, g) in held])
    us = Sym[]
    _total_derivative_walk!(us, x, S)
    (isempty(us) || length(us) > 4) && return nothing
    # (each term's degree in the functions, one more derivative: the product of them all,
    # or of one's square)
    for P in (prod(us), (length(us) == 1 ? Sym[us[1]^2 / 2] : Sym[])...)
        iszero(expand(diff(P, x) - S)) && return P
    end
    nothing
end

# F (heaviside and dirac of m x + c, m a number, beside terms free of x) at x = v; at ±∞
# heaviside is 1 or 0 by m's sign and dirac 0; nothing when F is not of that form
function _step_value_at(F::Sym, x::Sym, v::Sym)
    inf = v.kind == NUMBER && isfloat(v.num) && isinf(Float64(v.num))
    inf || return subs(F, x => v)
    s = Float64(v.num) > 0 ? 1 : -1
    ok = Ref(true)
    G = _replace_walk(F) do t
        (t.kind == FN && t.name in (:heaviside, :dirac)) || return nothing
        m = expand(subs(t.args[1], x => ONE) - subs(t.args[1], x => ZERO))
        (m.kind == NUMBER && !iszero(m.num)) || (ok[] = false; return nothing)
        t.name === :dirac && return ZERO
        return (sign(m.num) > 0) == (s > 0) ? ONE : ZERO
    end
    (ok[] && !has(G, x)) ? G : nothing
end

# an antiderivative in x of g when g is a derivative: u'(x) (∫ g dx = u), or u'(v) at a
# point a x + b linear in x (∫ u'(a x + b) dx = u(a x + b)/a; SymPy #6407); else nothing
function _deriv_antider(g::Sym, x::Sym)
    (g.kind == FN && g.name === :Derivative) || return nothing
    length(g.args) == 2 && _eq(g.args[2], x) && return g.args[1]
    length(g.args) == 3 || return nothing
    u, v = g.args[3], g.args[2]
    a = Base.inferencebarrier(diff)(u, x)::Sym     # (barriers: precompile inference)
    (iszero(a) || has(a, x)) && return nothing
    (Base.inferencebarrier(subs)(g.args[1], v => u)::Sym) / a
end

# f = rest + Σ cᵢ gᵢ, the gᵢ the terms with an unknown function of x (f(x), a derivative
# of one, a held Sum or Integral), cᵢ their factors free of x: the integrator does not
# take those (RischNotImplemented on SymFunction; SymPy #25457, #26116, #26249), so
# their integrals are held and the rest integrated
function _split_opaque(f::Sym, x::Sym)
    held = Tuple{Sym,Sym}[]
    _has_opaque(f, x) || return f, held
    terms = f.kind == ADD ? [Sym(c) * a for (c, a) in zip(f.coefs, f.args)] : [f]
    rest = f.kind == ADD ? Sym(f.num) : ZERO
    for t in terms
        if !_has_opaque(t, x)
            rest += t
        elseif t.kind == MUL
            c = Sym(t.num) * prod((b^p for (b, p) in zip(t.args, t.exps) if !has(b, x) && !has(p, x)); init = ONE)
            push!(held, (c, cancel(t / c)))
        else
            push!(held, (ONE, t))
        end
    end
    rest, held
end

_has_opaque(e::Sym, x::Sym) = has(e, x) &&
    ((e.kind == FN && (e.name in (:Derivative, :Integral, :Sum, :Product) ||
                       (!haskey(FUNCTION_RULES, e.name) && !(e.name in _NO_CHAIN)))) ||
     any(a -> _has_opaque(a, x), e.args) || (e.kind == MUL && any(a -> _has_opaque(a, x), e.exps)))

# the singular points of an antiderivative F, where it may jump; none when they cannot be
# located (F is then trusted to be continuous unless sampling finds a jump, _sampled_check);
# with whether they were located
# on a complex path x = t real (see _definite_integral), the points of (lo, hi) where
# a log, a fractional power or an atan in F has its argument w(x) cross its branch cut:
# Im w = 0 with Re w < 0 (log, powers), Re w = 0 with |Im w| > 1 (atan); for w polynomial
# in x, through its real and imaginary parts (√(2ix - 1 - i) crosses at x = 1/2)
function _path_cut_points(F::Sym, x::Sym, lo::Sym, hi::Sym)
    ws = Tuple{Sym,Bool}[]                                   # (w, is atan)
    _has_node(F, t -> begin
        if t.kind == FN && length(t.args) == 1 && t.name in (:log, :atan) && has(t.args[1], x)
            push!(ws, (t.args[1], t.name === :atan))
        elseif t.kind == POW && has(t.args[1], x) && t.args[2].kind == NUMBER && !_isint(t.args[2].num)
            push!(ws, (t.args[1], false))
        elseif t.kind == MUL                               # (a product keeps its powers apart)
            for (u, e) in zip(t.args, t.exps)
                has(u, x) && e.kind == NUMBER && !_isint(e.num) && push!(ws, (u, false))
            end
        end
        false
    end)
    a, b = real(_evalc(lo)), real(_evalc(hi))
    pts = Sym[]
    for (w, isatan) in ws
        we = expand(w)
        cw = expand(subs(conj(we), conj(x) => x))             # (x real)
        re, im_ = expand((we + cw) / 2), expand((we - cw) / (2IM))
        (has(re, IM) || has(im_, IM)) && continue
        zero_part, other = isatan ? (re, im_) : (im_, re)
        has(zero_part, x) || continue
        rs = try _solve_generic(zero_part ~ 0, x) catch err; err isa ArgumentError || rethrow(); continue end
        rs isa AbstractVector || continue
        for r in rs
            v = try _evalc(r) catch; continue end
            (v isa Number && abs(imag(v)) < 1e-12 && a < real(v) < b) || continue
            o = try real(_evalc(subs(other, x => r))) catch; continue end
            (isatan ? abs(o) > 1 : o < 0) && push!(pts, r)
        end
    end
    pts
end

function _jump_points(F::Sym, x::Sym, lo::Sym, hi::Sym)
    try
        _singular_points(F, x, lo, hi), true
    catch err
        err isa ArgumentError || rethrow()
        Sym[], false
    end
end

# F checked against f by sampling a finite numeric [lo, hi] (F and f in x alone): :branch
# when F' ≠ f somewhere (with the principal branches, x asin(x) + √(1 - x²) is no
# antiderivative of asin(x) for x > 1, where d/dx asin(x) = i/√(x² - 1); SymPy #14147),
# :jump when F jumps at a point not among S (a log whose complex argument crosses its
# cut, or an atan whose singular points could not be located; SymPy #13609), else :ok.
# Jumps are sought where F is complex, or always when `unlocated`.
function _sampled_check(F::Sym, f::Sym, x::Sym, lo::Sym, hi::Sym, S, unlocated::Bool)
    (_hassymbol(lo) || _hassymbol(hi) || _isinfpt(lo) || _isinfpt(hi)) && return :ok
    (all(p -> _eq(p, x), _named(F)) && all(p -> _eq(p, x), _named(f))) || return :ok
    a, b = minmax(real(_evalc(lo)), real(_evalc(hi)))
    (isfinite(a) && isfinite(b) && a < b) || return :ok
    val(e, t) = try ComplexF64(_evalc(subs(e, x => Sym(t)))) catch; ComplexF64(NaN) end
    nonreal(z) = isfinite(z) && abs(imag(z)) > 1e-9 * (1 + abs(z))
    # (points off the middle and the ends, where singular points tend to be)
    ts = [a + (b - a) * (i - 0.5 + 0.1234) / 7.25 for i in 1:7]
    # (an interval spanning orders of magnitude on one side of 0: geometric samples too,
    # so (1/10, 1) of (1/10, 100) is seen; x acos(1/x) is complex there; SymPy #7155)
    if a > 0 && b / a > 10
        append!(ts, [a * (b / a)^((i - 0.5 + 0.1234) / 7.25) for i in 1:7])
    elseif b < 0 && a / b > 10
        append!(ts, [b * (a / b)^((i - 0.5 + 0.1234) / 7.25) for i in 1:7])
    end
    # (an end at 0: samples toward it, where log(x^i) = i log(x) fails, x < e^-π; ∫₀¹ log(x^i)²
    # came out -2 from that antiderivative; SymPy #31017)
    iszero(a) && b > 0 && append!(ts, [b * 10.0^(-k - 0.1234) for k in 1:12])
    iszero(b) && a < 0 && append!(ts, [a * 10.0^(-k - 0.1234) for k in 1:12])
    fs = [val(f, t) for t in ts]
    Fs = [val(F, t) for t in ts]
    complexF = any(nonreal, Fs) || any(nonreal, fs)
    # (f real with complex constants inside, log(x^i)², also: its branches can be the
    # antiderivative's on part of the interval only)
    if any(nonreal, fs) || has(f, IM)
        for (t, ft) in zip(ts, fs)
            isfinite(ft) || continue
            dq(h) = (val(F, t + h) - val(F, t - h)) / 2h
            # (a step below |t| near 0, which may be a branch point of F)
            h = iszero(t) ? 1e-5 : min(1e-5 * (1 + abs(t)), abs(t) / 1000)
            d1, d2 = dq(h), dq(h / 16)
            (isfinite(d1) && isfinite(d2)) || continue
            # (a mismatch that persists as h shrinks: not a jump inside [t - h, t + h])
            abs(d1 - ft) > 1e-4 * (1 + abs(ft)) && abs(d2 - d1) <= 1e-3 * (1 + abs(d1)) && return :branch
        end
    end
    (complexF || unlocated) || return :ok
    n = 128
    us = [a + (b - a) * (i - 0.5) / n for i in 1:n]
    vs = [val(F, u) for u in us]
    count(isfinite, vs) < n ÷ 2 && return :ok
    scale = 1 + maximum(abs, filter(isfinite, vs))
    ds = [abs(vs[i + 1] - vs[i]) for i in 1:(n - 1)]
    fin = sort(filter(isfinite, ds))
    isempty(fin) && return :ok
    med = fin[max(1, end ÷ 2)]
    Sv = [real(_evalc(p)) for p in S if !_hassymbol(p)]
    for i in 1:(n - 1)
        (isfinite(ds[i]) && ds[i] > 20med + 1e-9scale) || continue
        l, r, fl, fr = us[i], us[i + 1], vs[i], vs[i + 1]
        for _ in 1:60
            m = (l + r) / 2
            fm = val(F, m)
            isfinite(fm) || break
            abs(fm - fl) >= abs(fr - fm) ? ((r, fr) = (m, fm)) : ((l, fl) = (m, fm))
        end
        abs(fr - fl) > 1e-6 * scale || continue
        lr = (l + r) / 2
        any(p -> abs(p - lr) <= 1e-6 * (1 + abs(p)), Sv) && continue   # split there already
        return :jump
    end
    :ok
end


# the zeros of z in x (all of them in [lo, hi] for sin and cos of a linear argument)
function _zeros_in(z::Sym, x::Sym, lo::Sym, hi::Sym)::Vector{Sym}
    # none, by bounds: 1 + t^2 sin(t)^2 ≥ 1 (#27139)
    _sign_on(z, x, _num_end(lo, -Inf), _num_end(hi, Inf)) === nothing || return Sym[]
    if z.kind == FN && z.name in (:sin, :cos) && length(z.args) == 1
        u = z.args[1]
        k = expand(diff(u, x))
        (has(k, x) || iszero(k)) && throw(ArgumentError("integrate: cannot locate the singular points of the integrand (at the zeros of $z)"))
        (_hassymbol(lo) || _hassymbol(hi) || _hassymbol(subs(u, x => 0))) &&
            throw(ArgumentError("integrate: cannot locate the singular points of the integrand (at the zeros of $z) for symbolic limits"))
        (_isinfpt(lo) || _isinfpt(hi)) &&
            throw(ArgumentError("integrate: the integrand is singular at infinitely many points (the zeros of $z)"))
        off = z.name === :cos ? PI / 2 : ZERO               # u = off + nπ
        ua, ub = N(subs(u, x => lo)), N(subs(u, x => hi))
        # complex u = a + k x (an integral along a complex path): x = (off + nπ - a)/k is
        # real for one n at most, where Im((nπ + off - a)/k) = 0 (csc on a vertical
        # segment raised a MethodError comparing complex numbers; SymPy #31017)
        if !(ua isa Real && ub isa Real)
            kv, av = complex(N(k)), complex(N(subs(u, x => 0)) - N(off))
            abs(imag(π / kv)) < 1e-12 && return Sym[]
            n = round(Int, imag(av / kv) / imag(π / kv))
            abs(imag((n * π - av) / kv)) < 1e-9 * max(1, abs((n * π - av) / kv)) || return Sym[]
            return Sym[expand(x - (u - (off + n * PI)) / k)]
        end
        n1, n2 = floor(Int, (min(ua, ub) - N(off)) / π) - 1, ceil(Int, (max(ua, ub) - N(off)) / π) + 1
        return Sym[expand(x - (u - (off + n * PI)) / k) for n in n1:n2]
    end
    rs = try _solve_generic(z ~ 0, x) catch err
        err isa ArgumentError || rethrow()
        throw(ArgumentError("integrate: cannot locate the singular points of the integrand (the zeros of $z)"))
    end
    rs isa AbstractVector || throw(ArgumentError("integrate: cannot locate the singular points of the integrand (the zeros of $z)"))
    P = _trig_period(z, x)
    P === nothing && return Sym[r for r in rs]
    # periodic: solve gives one period's zeros; repeat the real ones across [lo, hi]
    vs = [(r, v) for r in rs for v in (try N(r) catch; nothing end,) if v isa Real]
    isempty(vs) && return Sym[r for r in rs]
    (_isinfpt(lo) || _isinfpt(hi)) &&
        throw(ArgumentError("integrate: the integrand is singular at infinitely many points (the zeros of $z)"))
    (_hassymbol(lo) || _hassymbol(hi)) &&
        throw(ArgumentError("integrate: cannot locate the singular points of the integrand (at the zeros of $z) for symbolic limits"))
    a, b = minmax(N(lo), N(hi))
    p = N(P)
    Sym[expand(r + n * P) for (r, v) in vs for n in (floor(Int, (a - v) / p) - 1):(ceil(Int, (b - v) / p) + 1)]
end

# a limit of integration as a Float64, or `inf` when it is symbolic
function _num_end(e::Sym, inf::Float64)::Float64
    _hassymbol(e) && return inf
    v = try N(e) catch; return inf end
    v isa Real ? Float64(v) : inf
end



# f(x) = h(kx + c), with the parameters only in c and h periodic, over a whole number n of
# its periods (k(hi - lo) = nP): (n/k) ∫₀ᴾ h, whatever c is (∫₀¹ |cos(π(x - y))| dx = 2/π
# for every real y). nothing otherwise.
function _definite_whole_periods(f::Sym, x::Sym, lo::Sym, hi::Sym, antider, A, pv::Bool, refined::Bool = false)
    (_isinfpt(lo) || _isinfpt(hi) || _hassymbol(lo) || _hassymbol(hi)) && return nothing
    # (|exp(2πix) + exp(2πiy)| in its real form √2 √(cos(2π(x - y)) + 1), the parameters real)
    if !refined && _has_fn(f, (:abs, :real, :imag, :conj))
        Ax = _with_fact(A, x ∈ ℝ)
        fr = Ax === nothing ? f : _refine(f, Ax)
        v = isequal(fr, f) ? nothing : _definite_whole_periods(fr, x, lo, hi, antider, A, pv, true)
        v === nothing || return v
    end
    fs = setdiff(free_symbols(f), [x])
    isempty(fs) && return nothing
    args = _fn_args!(Sym[], f, x)
    i = findfirst(args) do a
        ka = expand(diff(a, x))
        !_hassymbol(ka) && !iszero(ka) && _hassymbol(expand(a - ka * x))
    end
    i === nothing && return nothing
    k = expand(diff(args[i], x))
    c = expand(args[i] - k * x)
    h = expand(subs(f, x => (x - c) / k))
    any(v -> has(h, v), fs) && return nothing
    P = _trig_period(h, x)
    P === nothing && return nothing
    # (a shorter period: |cos x| has π)
    while iszero(expand(subs(h, x => x + P / 2) - h))
        P = P / 2
    end
    n = cancel(k * (hi - lo) / P)
    (n.kind == NUMBER && isinteger(n.num) && !iszero(n)) || return nothing
    v = _definite(h, x, ZERO, P, antider, A, pv)
    v isa Sym ? n / k * v : nothing
end

# a piecewise integrand (abs, sign, max, min, heaviside, piecewise) over numeric limits:
# the sum over the intervals between the points inside where a condition changes, each
# with its pieces fixed. A periodic condition (sin(2x) ≥ 0) changes in every period, and
# an antiderivative found by pieces knows only one period's points, so |sin(2x)| over
# [0, 2π] would come out as 2, not 4. nothing when there is nothing to split.
function _definite_by_pieces(f::Sym, x::Sym, lo::Sym, hi::Sym, antider, A, pv::Bool)
    (_isinfpt(lo) || _isinfpt(hi) || _hassymbol(lo) || _hassymbol(hi)) && return nothing
    g = piecewise(f)
    _haspieces(g, x) || return nothing
    a, b = N(lo), N(hi)
    (a isa Real && b isa Real) || return nothing
    a, b = minmax(a, b)
    # conditions of one sign on [a, b] by bounds (|3 + cos(3x)^5/2 - …| ≥ 1, #27283)
    g = _settle_conditions(g, x, a, b)
    _haspieces(g, x) || return isequal(g, f) ? nothing : _definite(g, x, lo, hi, antider, A, pv)
    cuts = _piece_cuts(g, x, a, b)
    cuts === nothing && return nothing
    if isempty(cuts)                         # the pieces are fixed on the interval
        gi = _pieces_at(g, x, Sym(SymNumber(rationalize(BigInt, (a + b) / 2; tol = (b - a) / 8))))
        # (the same integrand back would only come here again)
        return gi === nothing || isequal(gi, f) ? nothing : _definite(gi, x, lo, hi, antider, A, pv)
    end
    pts = Sym[(N(lo) <= N(hi) ? lo : hi); cuts; (N(lo) <= N(hi) ? hi : lo)]
    terms = Tuple{Int,Sym}[]
    for i in 1:(length(pts) - 1)
        p, q = pts[i], pts[i + 1]
        u, w = Float64(N(p)), Float64(N(q))
        m = Sym(SymNumber(rationalize(BigInt, (u + w) / 2; tol = (w - u) / 8)))
        gi = _pieces_at(g, x, m)
        gi === nothing && return nothing
        v = _definite(gi, x, p, q, antider, A, pv)
        v isa Sym || return nothing
        push!(terms, (1, v))
    end
    v = _sum_values(terms, A)
    N(lo) <= N(hi) ? v : -v
end

# (for _piece_cuts) the points in n pushed to out; ok[] = false when they can't be found
function _piece_cuts_visit(out, ok, x::Sym, a::Real, b::Real, n::Sym)
    ok[] || return
    if n.kind == FN && (haskey(_COND_RELS, n.name) || n.name === :heaviside) && has(n, x)
        u = haskey(_COND_RELS, n.name) ? n.args[1] - n.args[2] : n.args[1]
        rs = try _solve_generic(u ~ 0, x) catch; (ok[] = false; return) end
        rs isa AbstractVector || (ok[] = false; return)
        # and where u is not defined, as it may change sign there (atan(1/x) at 0,
        # where the midpoint was then taken; SymPy #20755)
        for z in unique(_zero_sets!(Sym[], u, x))
            zs = try _solve_generic(z ~ 0, x) catch; continue end
            zs isa AbstractVector && (rs = vcat(rs, zs))
        end
        P = _trig_period(u, x)
        p = P === nothing ? nothing : N(P)
        for r in rs
            _hassymbol(r) && (ok[] = false; return)
            v = try N(r) catch; continue end
            v isa Real || continue
            ns = p === nothing ? (0:0) : ((floor(Int, (a - v) / p) - 1):(ceil(Int, (b - v) / p) + 1))
            for k in ns
                c = p === nothing ? r : expand(r + k * P)
                w = v + (p === nothing ? 0 : k * p)
                (a < w < b) && !any(q -> isapprox(N(q), w; atol = 1e-12), out) && push!(out, c)
            end
        end
    end
    foreach(t -> _piece_cuts_visit(out, ok, x, a, b, t), n.args)
    n.kind == MUL && foreach(t -> _piece_cuts_visit(out, ok, x, a, b, t), n.exps)
end

# the points strictly inside (a, b) where a condition of g in x changes, sorted, with a
# periodic condition's points repeated over the interval; nothing when they can't be found
function _piece_cuts(g::Sym, x::Sym, a::Real, b::Real)
    out = Sym[]
    ok = Ref(true)
    _piece_cuts_visit(out, ok, x, a, b, g)
    ok[] || return nothing
    sort!(out; by = N)
end

# the sign oracle for an integrator: the sign of a parameter expression under A, as 1 or
# -1, or nothing when A does not decide it
function _sign_oracle(A::Assumptions)
    function (p)
        q = _oracle_sym(p)
        q === nothing && return nothing
        m = _signs(q, A)
        m == _POS ? 1 : m == _NEG ? -1 : _fact_sign(q, A)
    end
end

# the oracle's question as a Sym, or nothing when it can't be read. RischIntegrate asks in
# the terms of its answer, but some of its steps (u-substitution, parameter radicals) work
# on Julia expressions even for a Sym integrand and ask about an Expr, such as :(1 / c).
_oracle_sym(p::Sym) = p
_oracle_sym(p::Number) = Sym(p)
function _oracle_sym(p::Union{Expr,Symbol})
    q = try _expr_sym(p) catch err
        err isa InterruptException && rethrow()
        nothing
    end
    q isa Sym ? q : q isa Number ? Sym(q) : nothing
end
_oracle_sym(p) = nothing

# an Expr of calls, names and numbers as a Sym: a function name is SymJ's, else Base's
_expr_sym(p) = p
function _expr_sym(p::Symbol)
    p in (:pi, :π) && return Sym(π)
    p === :im && return SymJ.IM
    Sym(p)
end
function _expr_sym(p::Expr)
    p.head === :call && p.args[1] isa Symbol || throw(ArgumentError("not a call: $p"))
    f = p.args[1]
    fn = isdefined(SymJ, f) ? getfield(SymJ, f) : isdefined(Base, f) ? getfield(Base, f) :
        throw(ArgumentError("unknown function $f"))
    fn(map(_expr_sym, p.args[2:end])...)
end

# the sign of q from a strict fact d > 0 or d < 0 when q/d or q·d is a nonzero number
# (t² - 1 > 0, which _signs leaves open, as |t| > 1 is two intervals, decides t² - 1 and
# -1/(t² - 1))
function _fact_sign(q::Sym, A::Assumptions)
    _hassymbol(q) || return nothing
    for f in A.facts
        (f isa Relation && f.op in (:gt, :lt)) || continue
        d = f.lhs - f.rhs
        _hassymbol(d) || continue
        s = f.op === :gt ? 1 : -1
        for r in (cancel(q / d), cancel(q * d))
            r.kind == NUMBER && r.num isa Real && !iszero(r.num) && return s * Int(sign(r.num))
        end
    end
    nothing
end

# drop_removable_singularities = true: a case p = q whose value is the limit of the
# general formula as p → q (both sides) is a removable singularity of that formula, and
# is merged into it (∫₀¹ e^{ct} dt: (e^c - 1)/c, its value 1 at c = 0 the limit), the
# condition p ≠ q dropped from the general case. Repeated until none is left; a single
# case left with no conditions is its value.
function _drop_removable(v)
    v isa Cases || return v
    cs = collect(v.cases)
    changed = true
    while changed
        changed = false
        for (i, (ci, vi)) in enumerate(cs)
            k = findfirst(c -> c isa Relation && c.op === :eq && _isnamed(c.lhs), ci)
            k === nothing && continue
            eq = ci[k]
            rest = ci[[j for j in eachindex(ci) if j != k]]
            # the general case: the same conditions with p ≠ q in place of p = q
            j = findfirst(eachindex(cs)) do j
                j == i && return false
                cj = cs[j].first
                length(cj) == length(ci) || return false
                m = findfirst(c -> c isa Relation && c.op === :ne && _eq(c.lhs, eq.lhs) && _eq(c.rhs, eq.rhs), cj)
                m !== nothing && all(c -> any(r -> isequal(r, c), rest), cj[[t for t in eachindex(cj) if t != m]])
            end
            j === nothing && continue
            g = cs[j].second
            (g isa Sym && vi isa Sym) || continue
            _removable_at(g, eq.lhs, eq.rhs, vi) || continue
            cg = cs[j].first
            cs[j] = Any[c for c in cg if !(c isa Relation && c.op === :ne && _eq(c.lhs, eq.lhs) && _eq(c.rhs, eq.rhs))] => g
            deleteat!(cs, i)
            changed = true
            break
        end
    end
    length(cs) == 1 && isempty(cs[1].first) && return cs[1].second
    typeof(v)(cs)
end

# is val the limit of g as p → q, from both sides? (g simplified when the limit fails:
# -i e^{ib}/b + i e^{-ib}/b is 2 sin(b)/b)
function _removable_at(g::Sym, p::Sym, q::Sym, val::Sym)
    lim(h, dir) = try
        limit(h, p => q; dir = dir)
    catch err
        err isa Union{GruntzError,ArgumentError,DomainError} || rethrow()
        nothing
    end
    for dir in (:+, :-)
        L = lim(g, dir)
        L === nothing && (L = lim(simplify(g), dir))
        L === nothing && return false
        L isa Sym || return false
        d = cancel(L - val)
        iszero(d) || (!_hassymbol(d) && abs(N(d)) < 1e-12) || return false
    end
    true
end


# a piecewise integrand whose breakpoints in x move with one parameter y (a convolution
# of boxes: 0, 1, y - 1, y): the values of y where two of them (or one and a finite end)
# meet cut its line into intervals, on each of which their order is fixed; the integral
# on each, under that interval's assumption, makes a piecewise function of y (SymPy
# #23761). nothing when the points are not linear in one parameter.
const _PARAM_CUTS_MAX = 12
function _definite_param_pieces(f::Sym, x::Sym, lo::Sym, hi::Sym, antider, A, pv::Bool)
    (_hassymbol(lo) || _hassymbol(hi)) && return nothing
    g = piecewise(f)
    _haspieces(g, x) || return nothing
    bps = _all_breakpoints(g, x)
    (bps === nothing || !any(_hassymbol, bps)) && return nothing
    ys = unique(s for r in bps for s in free_symbols(r))
    length(ys) == 1 || return nothing
    y = only(ys)
    function lin(r)
        c1 = try coeff(expand(r), y, 1) catch; return nothing end
        c0 = expand(r - c1 * y)
        (c1.kind == NUMBER && c0.kind == NUMBER) ? (c1.num, c0.num) : nothing
    end
    ls = map(lin, bps)
    any(isnothing, ls) && return nothing
    ends = [p for p in (lo, hi) if !_isinfpt(p)]
    crit = Float64[]
    addc(v) = (isfinite(v) && !any(c -> isapprox(c, v; atol = 1e-12), crit)) && push!(crit, v)
    for i in eachindex(ls)
        a1, b1 = ls[i]
        for j in 1:(i - 1)
            a2, b2 = ls[j]
            a1 == a2 || addc(Float64((b2 - b1) / (a1 - a2)))
        end
        for e in ends
            iszero(a1) || addc(Float64((e.num - b1) / a1))
        end
    end
    isempty(crit) && return nothing
    length(crit) <= _PARAM_CUTS_MAX || return nothing
    sort!(crit)
    cy = [Sym(SymNumber(rationalize(BigInt, c; tol = 1e-14))) for c in crit]
    pieces = Pair[]
    for k in 0:length(crit)
        y0 = k == 0 ? crit[1] - 1 : k == length(crit) ? crit[end] + 1 : (crit[k] + crit[k+1]) / 2
        Ak = A
        k > 0 && (Ak = _with_fact(Ak, Relation(:gt, y, cy[k])))
        Ak === nothing && continue
        k < length(crit) && (Ak = _with_fact(Ak, Relation(:lt, y, cy[k+1])))
        Ak === nothing && continue
        # the points inside (lo, hi) at y0, in order
        l0, h0 = Float64(N(lo)), Float64(N(hi))
        vals = [(Float64(a) * y0 + Float64(b), r) for ((a, b), r) in zip(ls, bps)]
        inside = sort!([(v, r) for (v, r) in vals if l0 < v < h0]; by = first)
        pts = Tuple{Float64,Sym}[(l0, lo); inside; (h0, hi)]
        total = ZERO
        ysub = y => Sym(SymNumber(rationalize(BigInt, y0; tol = 1e-14)))
        for i in 1:(length(pts) - 1)
            (u, p), (w, q) = pts[i], pts[i+1]
            isapprox(u, w; atol = 1e-12) && continue
            m = isinf(u) ? w - 1 : isinf(w) ? u + 1 : (u + w) / 2
            gi = _pieces_at(g, x, Sym(SymNumber(rationalize(BigInt, m; tol = 1e-9))); extra = (ysub,))
            gi === nothing && return nothing
            v = _definite(gi, x, p, q, antider, Ak, pv)
            v isa Sym || return nothing
            total += v
        end
        c = k == length(crit) ? true : (y ≦ cy[k+1])
        push!(pieces, c => simplify(total))
    end
    isempty(pieces) && return nothing
    piecewise(pieces...)
end

# whether e has a trigonometric function of x
_trig_of(e::Sym, x::Sym) = (e.kind == FN && e.name in _TRIGFNS && has(e, x)) ||
    any(a -> _trig_of(a, x), e.args) || (e.kind == MUL && any(p -> _trig_of(p, x), e.exps))

# (for _all_breakpoints) the breakpoints in n pushed to out; ok[] = false when one can't be found
function _all_breakpoints_visit(out, ok, x::Sym, n::Sym)
    ok[] || return
    if n.kind == FN && (haskey(_COND_RELS, n.name) || n.name === :heaviside) && has(n, x)
        u = haskey(_COND_RELS, n.name) ? n.args[1] - n.args[2] : n.args[1]
        # a periodic condition (cos(π(x - y)) < 0) changes at infinitely many points,
        # not the few a solver returns
        _trig_of(u, x) && (ok[] = false; return)
        rs = try _solve_generic(u ~ 0, x) catch; (ok[] = false; return) end
        rs isa AbstractVector || (ok[] = false; return)
        for r in rs
            (_hassymbol(r) || _isreal_const(r) === true) || continue
            any(q -> iszero(expand(q - r)), out) || push!(out, r)
        end
        n.name === :heaviside && return
    end
    foreach(t -> _all_breakpoints_visit(out, ok, x, t), n.args)
    n.kind == MUL && foreach(t -> _all_breakpoints_visit(out, ok, x, t), n.exps)
end

# every breakpoint of g in x, numeric or with parameters; nothing when one can't be found
function _all_breakpoints(e::Sym, x::Sym)
    out = Sym[]
    ok = Ref(true)
    _all_breakpoints_visit(out, ok, x, e)
    ok[] && !isempty(out) ? out : nothing
end

# f without its odd terms in x (f(-x) = -f(x)) that have no singular point on [lo, hi];
# nothing when there are none
function _drop_odd_terms(f::Sym, x::Sym, lo::Sym, hi::Sym)
    odd(t) = iszero(expand(subs(t, x => -x) + t))
    ok(t) = isempty(_singular_points(t, x, lo, hi))
    odd(f) && ok(f) && return ZERO
    e = f.kind == ADD ? f : expand(f)
    e.kind == ADD || return nothing
    terms = [Sym(c) * t for (c, t) in zip(e.coefs, e.args)]
    keep = [!(has(t, x) && odd(t) && ok(t)) for t in terms]
    all(keep) && return nothing
    _add_many(t for (t, k) in zip(terms, keep) if k) + Sym(e.num)
end

# f = n/d with d(s) = 0, d'(s) ≠ 0 and n(s) ≠ 0 (decided under A)
function _simple_pole(f::Sym, x::Sym, s::Sym, A)
    n, d = numer_denom(f)
    has(d, x) || return false
    at(e) = try simplify(subs(e, x => s)) catch err; err isa InterruptException && rethrow(); nothing end
    nonzero(v) = v isa Sym && (_hassymbol(v) ? (try _decide(Relation(:ne, v, ZERO), A) catch; false end) :
                               (w = try N(v) catch; nothing end; w isa Number && isfinite(w) && abs(w) > 1e-12))
    d0 = at(d)
    d0 isa Sym && iszero(d0) || return false
    nonzero(at(diff(d, x))) && nonzero(at(n))
end

# points that are one point merged: equal, or equal in value (at sample values of their
# parameters): acos(-C) and 2atan((C + 1)/√(1 - C²)) (SymPy #23613)
function _same_points(S::Vector{Sym})
    out = Sym[]
    for p in S
        any(q -> _eq(p, q) || _same_value(p, q), out) || push!(out, p)
    end
    out
end

# integrals over (-∞, ∞) or (0, ∞) with no elementary antiderivative, by known values and
# parts: a sum term by term; c sin(a x²), c cos(a x²) (Fresnel: ∫ sin(ax²) dx over the
# line is sign(a) √(π/(2|a|))); and n(x)/x² with n(0) = 0 by parts, ∫ n'(x)/x dx with the
# boundary terms -n/x (∫ (cos(x²) - cos x)/x² dx = π - √(2π); SymPy #22487). nothing when
# none applies. depth bounds the parts.
# c log(sin x) or c log(cos x) over [0, π/2] (-π log 2/2) or [0, π] (-π log 2); nothing
function _definite_known_logtrig(g::Sym, x::Sym, l::Sym, h::Sym)
    c, t = g.kind == MUL && length(g.args) == 1 && _isone(g.exps[1]) ? (Sym(g.num), g.args[1]) : (ONE, g)
    (t.kind == FN && t.name === :log && length(t.args) == 1) || return nothing
    u = t.args[1]
    (u.kind == FN && u.name in (:sin, :cos) && _eq(u.args[1], x)) || return nothing
    iszero(l) || return nothing
    _eq(h, PI / 2) && return -c * PI * log(Sym(2)) / 2
    _eq(h, PI) && u.name === :sin && return -c * PI * log(Sym(2))
    nothing
end

# x q(x) over a finite [a, b] with q(a + b - x) = q(x): (a + b)/2 ∫ q (x → a + b - x);
# nothing when g is not of that form or ∫ q is not found
function _definite_reflect(g::Sym, x::Sym, l::Sym, h::Sym, antider, A, pv::Bool, depth::Int)
    (g.kind == MUL && any(i -> _eq(g.args[i], x) && _isone(g.exps[i]), eachindex(g.args))) || return nothing
    q = g / x
    s = expand(l + h)
    has(q, x) || return nothing
    (try iszero(simplify(subs(q, x => s - x) - q)) catch err; err isa InterruptException && rethrow(); false end) || return nothing
    w = try
        _definite(q, x, l, h, antider, A, pv)
    catch err
        err isa InterruptException && rethrow()
        _definite_fallback(q, x, l, h, antider, A, pv, depth - 1)
    end
    w isa Sym ? simplify(s / 2 * w) : nothing
end

function _definite_fallback(g::Sym, x::Sym, l::Sym, h::Sym, antider, A, pv::Bool, depth::Int)
    line = _isinfpt(l) && _infsign(l) < 0 && _isinfpt(h) && _infsign(h) > 0
    half = iszero(l) && _isinfpt(h) && _infsign(h) > 0
    # to +∞ from a finite point: an integrand whose limit there is not 0 (infinite, or a
    # nonzero number) diverges, ±∞ by its sign (eˣ e^(log² x) on (1, ∞); SymPy #20831)
    if !_isinfpt(l) && _isinfpt(h) && _infsign(h) > 0
        L = try limit(g, x => Inf; assume = A) catch err; err isa InterruptException && rethrow(); nothing end
        if L isa Sym && !_hassymbol(L)
            _isinfpt(L) && !has(L, IM) && return L
            (L.kind == NUMBER && !iszero(L.num) && isreal(L.num)) && return L.num > N0 ? Sym(Inf) : Sym(-Inf)
        end
    end
    # a finite interval [a, b]: x q(x) with q(a + b - x) = q(x) integrates to (a + b)/2 ∫ q
    # (∫₀^π x sin x/(1 + cos² x) = π²/4; SymPy #16396); and the known ∫ log sin, log cos
    # over [0, π/2] and [0, π] (-π log 2/2, -π log 2; SymPy #16084)
    if !_isinfpt(l) && !_isinfpt(h) && !_hassymbol(l) && !_hassymbol(h) && depth >= 1
        v = _definite_known_logtrig(g, x, l, h)
        v === nothing || return v
        w = _definite_reflect(g, x, l, h, antider, A, pv, depth)
        w === nothing || return w
    end
    # over (-∞, ∞): ∫₀^∞ (f(x) + f(-x)) dx when that sum is simpler (e^(-x²)/(1 + eˣ) has
    # the even part e^(-x²): √π/2; SymPy #19175)
    if line && depth >= 1
        ev = try simplify(g + subs(g, x => -x)) catch err; err isa InterruptException && rethrow(); nothing end
        if ev isa Sym && _nodes(ev) < _nodes(g)
            v = try _definite(ev, x, ZERO, h, antider, A, pv) catch err
                err isa InterruptException && rethrow()
                _definite_fallback(ev, x, ZERO, h, antider, A, pv, depth - 1)
            end
            v isa Sym && return v
        end
    end
    # ∫₀^∞ c xᵖ logᵏ(x) e^(-a x^q) dx = c dᵏ/dsᵏ [Γ(s/q)/(q a^(s/q))] at s = p + 1, for
    # a > 0, q > 0, p > -1 (e^(-x³): Γ(4/3); t log²(t) e^(-t): Γ''(2); SymPy #20685, #20043)
    if half
        v = _gamma_moment(g, x, A)
        v === nothing || return v
        v = _frullani(g, x)
        v === nothing || return v
    end
    (line || half) || return nothing
    one(t) = try
        _definite(t, x, l, h, antider, A, pv)
    catch err
        err isa InterruptException && rethrow()
        _definite_fallback(t, x, l, h, antider, A, pv, depth)
    end
    if g.kind == ADD
        iszero(g.num) || return nothing                  # a constant: divergent
        vs = [one(Sym(c) * t) for (c, t) in zip(g.coefs, g.args)]
        all(v -> v isa Sym, vs) || return nothing
        # terms divergent with opposite signs say nothing of the sum: not decided here,
        # not "∞ - ∞" (∫₀^∞ (atan(4x) - atan(2x))/x converges; SymPy #17058)
        sg = [_infsign(v) for v in vs if _isinfpt(v)]
        allequal(sg) || return nothing
        return _sum_values([(1, v) for v in vs], A)
    end
    c, t = _split_kfree(g, x)
    if t.kind == FN && t.name in (:sin, :cos) && length(t.args) == 1
        a = expand(t.args[1] / x^2)
        if a.kind == NUMBER && !iszero(a.num)
            v = sqrt(PI / (2 * abs(a)))
            t.name === :sin && a.num < N0 && (v = -v)
            return c * (line ? v : v / 2)
        end
    end
    depth >= 1 || return nothing
    n = expand(g * x^2)
    (has(n, x) && !has(numer_denom(cancel(n))[2], x)) || return nothing
    # n(0) = 0, by a limit where 0 cannot be substituted (x sin(a/x); SymPy #6154)
    n0 = try
        simplify(subs(n, x => ZERO))
    catch err
        err isa Union{DivisionByZero,DivideError,DomainError} || rethrow()
        _limit_or(n, x, ZERO, :+, A)
    end
    n0 isa Sym && iszero(n0) || return nothing
    B = -n / x
    ends = [_limit_or(B, x, Float64(h.num), :-, A), line ? _limit_or(B, x, -Inf, :+, A) : _limit_or(B, x, ZERO, :+, A)]
    all(e -> e isa Sym && !_isinfpt(e), ends) || return nothing
    rest = _definite_fallback_or(expand(diff(n, x) / x), x, l, h, antider, A, pv, depth - 1)
    rest isa Sym || return nothing
    simplify(ends[1] - ends[2] + rest)
end
function _gamma_moment(g::Sym, x::Sym, A)
    fs = g.kind == MUL ? [(b, p) for (b, p) in zip(g.args, g.exps)] :
         g.kind == POW ? [(g.args[1], g.args[2])] : [(g, ONE)]
    c = g.kind == MUL ? Sym(g.num) : ONE
    p, k, a, q = ZERO, 0, nothing, nothing
    for (b, e) in fs
        if !has(b, x) && !has(e, x)
            c *= b^e
        elseif _eq(b, x) && !has(e, x)
            p += e
        elseif b.kind == FN && b.name === :log && length(b.args) == 1 && _eq(b.args[1], x) &&
               e.kind == NUMBER && isexact(e.num) && _isint(e.num) && e.num > N0
            k += _toint(e.num)
        elseif b === E && has(e, x) && a === nothing
            w = expand(e)
            # -a x^q: a monomial in x
            (w.kind == MUL || w.kind == POW || _eq(w, x)) || return nothing
            qq = w.kind == MUL ? sum((ee for (bb, ee) in zip(w.args, w.exps) if _eq(bb, x)); init = ZERO) :
                 w.kind == POW ? (_eq(w.args[1], x) ? w.args[2] : return nothing) : ONE
            aa = cancel(-w / x^qq)
            has(aa, x) && return nothing
            a, q = aa, qq
        else
            return nothing
        end
    end
    (a === nothing || has(p, x)) && return nothing
    (q.kind == NUMBER && q.num > N0) || return nothing
    _decide(Relation(:gt, a, ZERO), A) || return nothing
    pv = _decide(Relation(:gt, p + 1, ZERO), A)
    # p ≤ -1: the integral diverges at 0; that case says so (an ArgumentError, a case's
    # value) rather than the whole failing with no elementary antiderivative (SymPy #15432)
    pv === true || throw(ArgumentError("integrate: the integral does not converge at 0 for $p ≤ -1"))
    s = Sym(Symbol("_gm_s"))
    F = apply_function(:gamma, Sym[s / q]) / (q * a^(s / q))
    for _ in 1:k
        F = diff(F, s)
    end
    simplify(c * subs(F, s => p + 1))
end

function _definite_fallback_or(t::Sym, x, l, h, antider, A, pv, depth)
    try
        _definite(t, x, l, h, antider, A, pv)
    catch err
        err isa InterruptException && rethrow()
        _definite_fallback(t, x, l, h, antider, A, pv, depth)
    end
end

# |f| ≤ g with each sin, cos factor of f bounded by 1, and x² g bounded at ±∞
function _abs_convergent_at_inf(f::Sym, x::Sym, A)
    trig(b, p) = b.kind == FN && b.name in (:sin, :cos) && length(b.args) == 1 && p.kind == NUMBER && p.num > N0
    g = f.kind == MUL ? Sym(f.num) * prod((b^p for (b, p) in zip(f.args, f.exps) if !trig(b, p)); init = ONE) : f
    (_hasfn(g, :sin) || _hasfn(g, :cos)) && return false
    for x0 in (Inf, -Inf)
        L = try limit(x^2 * g, x => x0; assume = A) catch err; err isa InterruptException && rethrow(); return false end
        (L isa Sym && !_hassymbol(L) && !_isinfpt(L) && L.kind == NUMBER) || return false
    end
    true
end

# A definite integral of f proven to have no elementary antiderivative, kept as the
# unevaluated Integral(f, x, lo, hi) (decided 2026-11-16), whose N is by quadrature: when f
# has no symbol but x, the ends are numbers, and the integral converges by these tests, so
# a divergent one is not kept as a value: at each singular point s in [lo, hi] (x - s) f → 0
# from inside, and at an infinite end x² f stays bounded, the sin and cos factors bounded by
# 1. nothing otherwise (∫₀¹ e^(x³), ∫₀¹∫₀¹ e^(-x²y²); SymPy #5326)
function _held_definite(f::Sym, x::Sym, lo::Sym, hi::Sym)
    all(s -> _eq(s, x), free_symbols(f)) || return nothing
    (_hassymbol(lo) || _hassymbol(hi)) && return nothing
    _hasfn(f, :Integral) && return nothing
    ok = try
        _held_convergent(f, x, lo, hi)
    catch err
        err isa InterruptException && rethrow()
        false
    end
    ok ? _mkfn_node(:Integral, Sym[f, x, lo, hi]) : nothing
end

function _held_convergent(f::Sym, x::Sym, lo::Sym, hi::Sym)
    a, b = _less(hi, lo, Assumptions()) ? (hi, lo) : (lo, hi)
    A = Assumptions()
    for s in _singular_points(f, x, a, b)
        _hassymbol(s) && return false
        v = try _evalc(s) catch; return false end
        abs(imag(v)) > 1e-12 && continue                     # off the line
        r = real(v)
        rl, rh = _isinfpt(a) ? -Inf : real(_evalc(a)), _isinfpt(b) ? Inf : real(_evalc(b))
        (rl - 1e-12 <= r <= rh + 1e-12) || continue
        for dir in (:+, :-)
            (dir === :- && r <= rl + 1e-12) && continue          # (only from inside)
            (dir === :+ && r >= rh - 1e-12) && continue
            L = limit((x - s) * f, x => s; dir, assume = A)
            (L isa Sym && iszero(L)) || return false
        end
    end
    trig(u, p) = u.kind == FN && u.name in (:sin, :cos) && length(u.args) == 1 && p.kind == NUMBER && p.num > N0
    g = f.kind == MUL ? Sym(f.num) * prod((u^p for (u, p) in zip(f.args, f.exps) if !trig(u, p)); init = ONE) : f
    for e in (a, b)
        _isinfpt(e) || continue
        (_hasfn(g, :sin) || _hasfn(g, :cos)) && return false
        L = limit(x^2 * g, x => e; assume = A)
        (L isa Sym && L.kind == NUMBER && !_isinfpt(L)) || return false
    end
    true
end

# Differentiation under the integral sign (Feynman's trick), for a definite integral kept as
# an unevaluated Integral (no elementary antiderivative; convergent, numeric ends, x alone):
# a constant c of f (a coefficient or an exponent, its occurrences ±c) becomes a parameter
# a, f(x, a), and with a base a₀ ∈ {0, 1} where ∫ f(x, a₀) is known (usually f(x, a₀) = 0),
#     I(c) = I(a₀) + ∫_{a₀}^{c} I'(a) da,   I'(a) = ∫ ∂f/∂a dx (a between a₀ and c).
# ∫₀^π log((1 + cos(x)/2)/(1 - cos(x)/2))/cos(x) dx: I'(a) = 2π/√(1 - a²), I = π²/3
# (SymPy #30869, #30677). integ is RischIntegrate's integrate. A value is kept only when it
# agrees with q, the integral's value by quadrature, so a constant for which exchanging the
# derivative and the integral is not valid gives no answer, not a wrong one; nothing when no
# constant works.
const _IN_FEYNMAN = ScopedValue(false)

function _feynman(f::Sym, x::Sym, lo::Sym, hi::Sym, q::Number, integ)
    _IN_FEYNMAN[] && return nothing
    isfinite(q) || return nothing
    with(_IN_FEYNMAN => true) do
        a = _fresh_dummy(f + x)
        for c in _feynman_constants(f)
            g = _feynman_param(f, c, a)
            has(g, a) || continue
            for a0 in (ZERO, ONE)
                _eq(a0, Sym(c)) && continue
                v = try
                    _feynman_try(f, g, x, a, Sym(c), a0, lo, hi, integ)
                catch err
                    err isa InterruptException && rethrow()
                    nothing
                end
                v === nothing && continue
                w = try N(v) catch; continue end
                abs(w - q) <= 1e-8 * (1 + abs(q)) && return v
            end
        end
        nothing
    end
end

# (for _feynman_constants) add applied to e's constants, depth first
function _feynman_constants_walk(add, e::Sym)
    k = e.kind
    if k == NUMBER
        add(e.num)
    elseif k == ADD
        add(e.num); foreach(add, e.coefs)
    elseif k == MUL
        add(e.num)
    end
    foreach(t -> _feynman_constants_walk(add, t), e.args)
    k == MUL && foreach(t -> _feynman_constants_walk(add, t), e.exps)
end

# the distinct |c| of f's exact constants other than 0 and 1, as they appear (at most 4)
function _feynman_constants(f::Sym)
    cs = Rational{BigInt}[]
    add(r::SymNumber) = (isexact(r) && (c = abs(_rat(r)); !iszero(c) && !isone(c) && !(c in cs)) && push!(cs, c))
    _feynman_constants_walk(add, f)
    cs[1:min(end, 4)]
end

# (for _feynman_param) e with num applied to each exact constant
function _feynman_param_rep(num, e::Sym)
    k = e.kind
    k == NUMBER && return num(e.num)
    k == ADD && return _add_many(vcat([num(e.num)], [num(w) * _feynman_param_rep(num, t) for (w, t) in zip(e.coefs, e.args)]))
    k == MUL && return num(e.num) * prod((_feynman_param_rep(num, b)^_feynman_param_rep(num, p) for (b, p) in zip(e.args, e.exps)); init = ONE)
    k == POW && return _feynman_param_rep(num, e.args[1])^_feynman_param_rep(num, e.args[2])
    k == FN && return apply_function(e.name, Sym[_feynman_param_rep(num, t) for t in e.args])
    e
end

# f with each exact constant ±c replaced by ±a
function _feynman_param(f::Sym, c::Rational{BigInt}, a::Sym)
    num(r::SymNumber) = isexact(r) && abs(_rat(r)) == c ? (_rat(r) > 0 ? a : -a) : Sym(r)
    _feynman_param_rep(num, f)
end

function _feynman_try(f, g, x, a, c, a0, lo, hi, integ)
    l, h = _less(c, a0, Assumptions()) ? (c, a0) : (a0, c)
    assume = (Relation(:gt, a, l), Relation(:lt, a, h))
    good(v) = v isa Sym && !_hasfn(v, :Integral) && !has(v, x)
    # (first, cheaply: ∂f/∂a has an elementary antiderivative in x, with no assumptions;
    # else the definite integral with a parameter, the costly part, is not tried)
    dg = diff(g, a)
    F = integ(dg, x)                     # (Cases when its form depends on signs of a)
    elem(v) = v isa Sym ? !_hasfn(v, :Integral) : v !== nothing   # (a RootSum: elementary)
    (elem(F) || F isa Cases && all(p -> elem(p.second), F.cases)) || return nothing
    # I(a₀): 0 where the integrand vanishes, else its integral (by the other methods)
    g0 = simplify(subs(g, a => a0))
    I0 = iszero(g0) ? ZERO : integ(g0, (x, lo, hi))
    good(I0) || return nothing
    # (refined under the assumptions on a: atan(√(1 - a)/√(1 + a)) as acos(a)/2, which
    # RischIntegrate then integrates in a)
    D = integ(dg, (x, lo, hi); assume)
    D isa Sym && (D = simplify(D; assume))
    (good(D) && has(D, a)) || return nothing
    G = integ(D, a; assume)
    (G isa Sym && !_hasfn(G, :Integral)) || return nothing
    Gc = limit(G, a => c; dir = _less(a0, c, Assumptions()) ? :- : :+, assume = Assumptions())
    G0 = limit(G, a => a0; dir = _less(a0, c, Assumptions()) ? :+ : :-, assume = Assumptions())
    (Gc isa Sym && G0 isa Sym && !_isinfpt(Gc) && !_isinfpt(G0)) || return nothing
    simplify(Gc - G0 + I0)
end
