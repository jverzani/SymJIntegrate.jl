# RischIntegrate's special functions on expressions, so answers with them are expressions
# (not an IntegralWithRootSums of Julia Exprs): Clausen functions, Re/Im of polylogarithms
# and of ₂F₁, the hyperbolic sine and cosine integrals. Derivatives in the angle φ:
#   Cl′ₙ = Cl_{n-1} (n even), -Cl_{n-1} (n odd), Cl₁(φ) = -log(2 - 2cos φ)/2;
#   ∂φ Re Liₙ(ρe^{iφ}) = -Im Li_{n-1}, ∂φ Im Liₙ = Re Li_{n-1}, with
#   Li₁ = -log(1 - z): Re = -log(1 - 2ρ cos φ + ρ²)/2, Im = atan(ρ sin φ/(1 - ρ cos φ)).
# (RischIntegrate 1.2 on; older versions, as on Julia 1.10, have none of them)
const RI_FUNCTIONS = [:clausen2 => 1, :clausen => 2, :repolylog => 3, :impolylog => 3,
                      :rehyp2f1 => 4, :imhyp2f1 => 4, :sinhint => 1, :coshint => 1]
_hasri(f) = isdefined(RischIntegrate, f)
for (f, n) in RI_FUNCTIONS, sig in SymJ._symbolic_signatures(n)
    _hasri(f) || continue
    args = [Symbol(:a, i) for i in 1:n]
    @eval RischIntegrate.$f($([:($a::$T) for (a, T) in zip(args, sig)]...)) =
        SymJ.apply_function($(QuoteNode(f)), Sym[$(args...)])
end

_cl1(φ) = -log(2 - 2cos(φ)) / 2
_cl(n, φ) = n == 1 ? _cl1(φ) : n == 2 ? RischIntegrate.clausen2(φ) : RischIntegrate.clausen(n, φ)
_isposint(a::Sym) = a.kind == SymJ.NUMBER && SymJ.isexact(a.num) && SymJ._isint(a.num) && a.num > SymJ.SymNumber(0)
function _dclausen(args, i)
    n, φ = args
    i == 2 && _isposint(n) && n.num > SymJ.SymNumber(1) || return nothing
    k = SymJ._toint(n.num)
    iseven(k) ? _cl(k - 1, φ) : -_cl(k - 1, φ)
end
_reli(n, ρ, φ) = n == 1 ? -log(1 - 2ρ * cos(φ) + ρ^2) / 2 : RischIntegrate.repolylog(n, ρ, φ)
_imli(n, ρ, φ) = n == 1 ? atan(ρ * sin(φ) / (1 - ρ * cos(φ))) : RischIntegrate.impolylog(n, ρ, φ)
function _dpolylog(re::Bool)
    (args, i) -> begin
        n, ρ, φ = args
        i == 3 && _isposint(n) && n.num > SymJ.SymNumber(1) || return nothing
        k = SymJ._toint(n.num)
        re ? -_imli(k - 1, ρ, φ) : _reli(k - 1, ρ, φ)
    end
end

function _init_symj()
    _SYMBOLIC_ON[] = _symbolic_on
    reg(name; kw...) = _hasri(name) && SymJ.register_function!(name; julia = getfield(RischIntegrate, name), kw...)
    # Cl₂(kπ) = 0 for integers k (sin(jkπ) = 0 in its series; ∫₀^(π/2) log sin x came out
    # with clausen2(π) left in; SymPy #16084)
    reg(:clausen2; diff = (args, i) -> _cl1(args[1]),
        eval = args -> (r = SymJ.cancel(args[1] / SymJ.PI); r.kind == SymJ.NUMBER && SymJ.isexact(r.num) && SymJ._isint(r.num) ? SymJ.ZERO : nothing))
    reg(:clausen; diff = _dclausen)
    reg(:repolylog; diff = _dpolylog(true))
    reg(:impolylog; diff = _dpolylog(false))
    reg(:rehyp2f1)
    reg(:imhyp2f1)
    reg(:sinhint; diff = (args, i) -> sinh(args[1]) / args[1])
    reg(:coshint; diff = (args, i) -> cosh(args[1]) / args[1])
    # the integrator SymJ uses inside (dsolve)
    # (RischIntegrate first, as for definite integrals: dsolve solves for y in its answers)
    SymJ._INTEGRATOR[] = (f, x) -> with(() -> _integrate(f, x), SymJ._LOG_ABS => false, _OPTS => _risch_first_options(_OPTS[]),
                                          _BUDGET => _Budget())
end

@setup_workload begin
    @compile_workload begin
        x, a, b, c, d = Sym(:x), Sym(:a), Sym(:b), Sym(:c), Sym(:d)
        for f in (x^3 - 2x + 1, 1 / (x^2 - 1), (2x + 3) / (x^2 + 2x + 5), 1 / (1 + x^3),
                  sqrt(1 + 3x), x / sqrt(4 - x^2), x^2 * (1 + x)^(1 // 3),    # algebraic
                  sqrt(5 - x^2), sqrt(7 - x^2), cos(x) / sqrt(sin(x)^3),
                  sin(x)^2 * cos(x), 1 / (2 + cos(x)), tan(x),                # trigonometric
                  1 / (3 + sin(x) + 2cos(x)), 1 / (7 + 3sin(x) - cos(x)), (sin(x) + 2cos(x)) / (sin(x) - cos(x)),
                  x * exp(2x), exp(x) * sin(x), log(x)^2, x * log(1 + x),     # exp and log
                  sin(x) * exp(cos(x)), exp(atan(x)) / (1 + x^2),
                  atan(x), x * asin(x),                                     # inverse trigonometric
                  1 / (a + x^2), 1 / (b + a * x^2), x^a * log(x),             # parameters
                  x^a * log(b * x), x^(a - 1) * cos(x^a), exp(a * x) * sin(b * x),
                  (a^2 - x^2)^(3 // 2), 1 / (1 + a * sin(x)),
                  (a * sin(x) + cos(x)) / (sin(x) + b * cos(x)), 1 / (a^2 * cos(x)^2 + sin(x)^2),
                  (a * sin(x) + b * cos(x)) / (c * sin(x) + d * cos(x)))
            # (an older RischIntegrate, the one Julia 1.10 gets, cannot do all of them)
            try integrate(f, x; method = :risch) catch end
        end
        P, H = SymJ.piecewise(x ≪ 0 => -x, true => x^2), SymJ.heaviside(x - 1)
        try integrate(P, x; method = :risch); integrate(x * H, x; method = :risch); integrate(cos(x) * SymJ.dirac(x - 1), x; method = :risch) catch end
        # Routes a first call on SymJ terms still compiled for 0.3–7 s after RischIntegrate's own
        # workload, which made :auto's 0.5 s quick try fail in a fresh session
        # (bench/risch_precompile_gaps.jl, sym mode). Some are in RischIntegrate's workload on Expr
        # terms, and some were left out of it to keep its precompilation short. Each runs in
        # under 0.35 s once compiled.
        e, f, g, m, n, p = Sym(:e), Sym(:f), Sym(:g), Sym(:m), Sym(:n), Sym(:p)
        for h in ((a * csc(f * x + e))^m * (b * cot(f * x + e))^n, log(a * tanh(x)), sin(x) / sqrt(x + 1),
                  exp(acsc(a * x)), x / ((8 - d * x^3) * sqrt(d * x^3 + 1)), (5 - x) / ((2x + 3)^3 * sqrt(3x^2 + 2)),
                  ((2n * (p + 1) + m + 1) * c * x^(2n) + b * (n * p + m + n + 1) * x^n + a * (m + 1)) *
                      (b * x^n + c * x^(2n) + a)^p * (g * x)^m,
                  1 / (1 + 2cos(x)), 1 / (1 + cos(x) / 2), 1 / (5 + 2sin(x) - cos(x)), 1 / (3cos(x) + 4sin(x) + 6),
                  x / sqrt(1 + x^2 + (1 + x^2)^(3 // 2)), sqrt(3 - x^2) / x, tan(x) * sqrt(tan(x)^4 + 1),
                  sqrt(a + a * cosh(d * x + c)) * x^3, 1 / x + (1 / x + 1) / (x + log(x))^(3 // 2),
                  asin(a * x)^3 / x^3, cosh(x) * log(cosh(x)^2 + 1)^2)
            try integrate(h, x; method = :risch) catch end
        end
        # answers with special functions (Ei, ₁F₁): not every term type has them
        for f in (exp(x) / x, exp(a * x) / x, 1 / log(x)^(2 + a))
            try integrate(f, x; method = :risch) catch end
        end
        # definite integrals (src/definite.jl, from SymJ): a first one otherwise compiled for
        # about 10 s. Limits at ±∞, a singular point inside, principal values, cases on a
        # parameter, an iterated integral
        y, oo = Sym(:y), SymJ.oo
        for (f, r, kw) in ((x^2, ((x, 0, 1),), (;)), (1 / (1 + x^2), ((x, -oo, oo),), (;)),
                           (sin(x) / x, ((x, 0, oo),), (;)), (exp(-a * x), ((x, 0, oo),), (;)),
                           (1 / (x^2 + a), ((x, 0, 1),), (;)), (x * sin(x) / (1 + cos(x)^2), ((x, 0, SymJ.PI),), (;)),
                           (1 / x, ((x, -1, 2),), (; principal_value = true)), (abs(x - 1), ((x, 0, 3),), (;)),
                           (x * y, ((x, 0, 1), (y, 0, 2)), (;)))
            try integrate(f, r...; kw...) catch end
        end
    end
end

