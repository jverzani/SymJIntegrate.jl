# The check of an answer F to ∫ f d(var), as RischIntegrate's scans of the Rubi sample do it
# (RischIntegrate-scans/rubi72k/worker72k_eh.jl: check, check1, check0, domain_check,
# check_big): F′ = f numerically, by central differences, at x = 0.31 and 0.57, with the
# parameters set to 1.13, 2.13, ... in alphabetical order. Then, in turn:
# - at the first two points where the integrand is real, when that isn't "verified"
#   (answers written for the real line compare there);
# - a "wrong" rechecked at two points where every real radicand is positive (an answer
#   written for the real domain of its radicals), then in 256-bit arithmetic with signed
#   zeros normalized (cancellation, and principal branches flipped by -0.0).
# Status: "verified", "wrong", or "unverified" (the answer couldn't be evaluated).
#
# f and F are Julia Exprs; the names in them are evaluated in this module, which defines
# Rubi's special functions (Ei, Si, FresnelS, LambertW, ...). A system whose answers use
# other names either renames them in its adapter or adds definitions here with
# RubiCheck.eval. An answer that isn't an Expr, Symbol or Number is called as F(t), or
# F(var => t, params...) (RischIntegrate's IntegralWithRootSums).
module RubiCheck

using SpecialFunctions, PolyLog, HypergeometricFunctions, QuadGK
export check, param_vals

# Rubi's names (and those of RischIntegrate's answers that have no package to come from)
polylog(n, z) = (v = PolyLog.li(Int(real(n)), z); (z isa Real && z <= 1) ? real(v) : v)
Ei(z) = expinti(z)
Ei(n::Integer, z) = expint(n, z)
FresnelS(z) = (1 + im) / 4 * (erf((1 + im) * sqrt(pi) * z / 2) - im * erf((1 - im) * sqrt(pi) * z / 2))
FresnelC(z) = (1 - im) / 4 * (erf((1 + im) * sqrt(pi) * z / 2) + im * erf((1 - im) * sqrt(pi) * z / 2))
function LambertW(z)
    w = log(1 + z)
    for _ in 1:100
        d = (w * exp(w) - z) / (exp(w) * (1 + w))
        w -= d
        abs(d) <= 1e-15 * max(1, abs(w)) && break
    end
    w
end
lambertw(z) = LambertW(z)
Si(z) = sinint(z)
Ci(z) = cosint(z)
# (any analytic branch has the derivative sin z/z, cos z/z: complex arguments by E₁)
SpecialFunctions.cosint(z::Complex) = -(expint(im * z) + expint(-im * z)) / 2
SpecialFunctions.sinint(z::Complex) = (expint(im * z) - expint(-im * z)) / (2im) + pi / 2
sinhint(z) = -im * sinint(im * z)
coshint(z) = cosint(im * z) - im * pi / 2
sinhint(z::Real) = real(sinhint(complex(z)))
coshint(z::Real) = z > 0 ? real(coshint(complex(z))) : coshint(complex(z))
Shi(z) = sinhint(z)
Chi(z) = coshint(z)
Zeta(z) = zeta(z)
Psi(z) = digamma(z)
Li(z) = Ei(log(z))                              # logarithmic integral
_₂F₁(a, b, c, z) = HypergeometricFunctions._₂F₁(a, b, c, z)
# Incomplete elliptic integrals in Mathematica's (and Rubi's) convention, by their defining
# integrals along the path from 0 to φ, the square root principal at each point:
# F(φ|m) = ∫ dθ/√(1 - m sin²θ), E(φ|m) = ∫ √(1 - m sin²θ) dθ,
# Π(n; φ|m) = ∫ dθ/((1 - n sin²θ)√(1 - m sin²θ)). (Carlson's forms agree only for
# |φ| ≤ π/2 and on some branches.) For real φ and m the path is split where
# 1 - m sin²θ = 0, the integrand's branch points.
function _ellint(h, φ, m)
    # h(s2, u) with s2 = sin²θ and u = 1 - m s2; on a real path u is real, made complex
    # with +0 imaginary part, so that √u of a negative u is +i√|u|
    if imag(φ) == 0 && imag(m) == 0
        φr, mr = real(φ), real(m)
        pts = Float64[0.0, φr]
        if mr > 1 && φr != 0
            θ0 = asin(1 / sqrt(mr))
            for k in floor(Int, min(0, φr) / π) - 1:ceil(Int, max(0, φr) / π) + 1, t in (k * π + θ0, k * π - θ0)
                min(0, φr) < t < max(0, φr) && push!(pts, t)
            end
        end
        sort!(pts; rev = φr < 0)
        return quadgk(θ -> (s2 = sin(θ)^2; u = complex(1 - mr * s2); iszero(u) ? zero(u) : h(s2, u)), pts...;
                      rtol = 1e-12, maxevals = 10^5)[1]
    end
    quadgk(t -> (θ = φ * t; s2 = sin(θ)^2; φ * h(s2, 1 - m * s2)), 0.0, 1.0; rtol = 1e-12, maxevals = 10^5)[1]
end
EllipticF(φ, m) = _ellint((s2, u) -> 1 / sqrt(u), φ, m)
EllipticE(φ, m) = _ellint((s2, u) -> sqrt(u), φ, m)
EllipticPi(n, φ, m) = _ellint((s2, u) -> 1 / ((1 - n * s2) * sqrt(u)), φ, m)
EllipticK(m) = EllipticF(pi / 2, m)
EllipticE(m) = EllipticE(pi / 2, m)
EllipticPi(n, m) = EllipticPi(n, pi / 2, m)
# Appell's F1(a; b1, b2; c; x, y) = Σₖ (a)ₖ(b1)ₖ/((c)ₖ k!) xᵏ ₂F₁(a + k, b2; c + k; y),
# for |x| < 1 (else with x and y exchanged); undefined (an error, "unverified") otherwise
# for |x| < 1 (else with x and y exchanged); with both |x|, |y| ≥ 1, by Picard's integral
# Γ(c)/(Γ(a)Γ(c - a)) ∫₀¹ t^(a-1) (1 - t)^(c-a-1) (1 - xt)^(-b1) (1 - yt)^(-b2) dt when
# Re c > Re a > 0; an error ("unverified") otherwise
function AppellF1(a, b1, b2, c, x, y)
    abs(x) < 1 || abs(y) >= 1 || return AppellF1(a, b2, b1, c, y, x)
    if abs(x) >= 1
        real(c) > real(a) > 0 || error("AppellF1: |x|, |y| ≥ 1")
        g(t) = t^(a - 1) * (1 - t)^(c - a - 1) * complex(1 - x * t)^(-b1) * complex(1 - y * t)^(-b2)
        return gamma(c) / (gamma(a) * gamma(c - a)) * quadgk(g, 0.0, 1.0; rtol = 1e-12, maxevals = 10^5)[1]
    end
    acc, t = zero(complex(float(x))), one(complex(float(x)))
    for k in 0:2000
        term = t * _₂F₁(a + k, b2, c + k, y)
        acc += term
        k > 5 && abs(term) < 1e-16 * abs(acc) && break
        t *= (a + k) * (b1 + k) / ((c + k) * (k + 1)) * x
    end
    acc
end
# SymJ's piecewise answers: piecewise(cond => value, ..., true => value), conditions with
# ≪ (<), ≫ (>), ≦ (≤), ≧ (≥), on real parts
≪(a, b) = real(a) < real(b)
≫(a, b) = real(a) > real(b)
≦(a, b) = real(a) <= real(b)
≧(a, b) = real(a) >= real(b)
function piecewise(ps::Pair...)
    for p in ps
        p.first == true && return p.second
    end
    error("piecewise: no case holds")
end

subst(ex, vals) = ex isa Symbol ? get(vals, ex, ex) : ex isa Expr ? Expr(ex.head, (subst(a, vals) for a in ex.args)...) : ex
const CONSTS = Set([:π, :ℯ, :I, :im, :pi])
function freesyms(e, acc = Set{Symbol}())
    if e isa Symbol
        e in CONSTS || push!(acc, e)
    elseif e isa Expr && e.head === :call
        foreach(a -> freesyms(a, acc), e.args[2:end])
    end
    acc
end
# the k-th parameter (sorted by name) gets k + 0.13
function param_vals(f, var)
    ps = sort([string(s) for s in freesyms(f) if s !== var])
    Dict{Symbol,Float64}(Symbol(p) => k + 0.13 for (k, p) in enumerate(ps))
end
isexpr_answer(F) = F isa Union{Expr,Symbol,Number}

function ev(ex, var, x0, cplx, pv)
    vals = Dict{Symbol,Any}(k => (cplx ? complex(v) : v) for (k, v) in pv)
    vals[var] = cplx ? complex(x0) : x0
    vals[:I] = im
    u = Core.eval(@__MODULE__, subst(ex, vals))
    u isa Number ? complex(u) : nothing
end
const RPTS = (0.31, 0.57, 0.13, 0.05, 0.21, -0.43, 1.37, 2.71, -1.63, 0.83, -0.77, 3.3, -2.9, 5.1)
# √ of a negative literal: the complex root
# (and a negative literal raised to a power, (-1)^(2/3) in an answer: complex, the
# principal branch, where Julia's real power is a DomainError)
function cneg(ex)
    ex isa Expr || return ex
    if ex.head === :call && ex.args[1] === :sqrt && length(ex.args) == 2 && ex.args[2] isa Real && ex.args[2] < 0
        return complex(0, sqrt(-big(ex.args[2])))
    end
    if ex.head === :call && ex.args[1] === :^ && length(ex.args) == 3 && ex.args[2] isa Real && ex.args[2] < 0
        return Expr(:call, :^, complex(float(ex.args[2])), cneg(ex.args[3]))
    end
    Expr(ex.head, map(cneg, ex.args)...)
end
# I as sqrt(-1) in the integrand (as RischIntegrate's scan gives it to the integrator)
fixI(ex) = ex === :I ? :(sqrt(-1)) : ex isa Expr ? Expr(ex.head, map(fixI, ex.args)...) : ex

function check(f, F, var, pv = param_vals(f, var))
    f = cneg(fixI(f))
    isexpr_answer(F) && (F = cneg(F))
    r = check1(f, F, var, pv)
    r == "wrong" || return r
    rd = try domain_check(f, F, var, pv) catch; nothing end
    rd == "verified" && return rd
    isexpr_answer(F) || return r
    rb = try check_big(f, F, var, pv) catch; nothing end
    rb === nothing ? r : rb
end
function radicands!(acc, e)
    e isa Expr && e.head === :call || return acc
    if e.args[1] === :sqrt && length(e.args) == 2
        push!(acc, e.args[2])
    elseif e.args[1] === :^ && length(e.args) == 3
        k = try freesyms(e.args[3]) |> isempty ? Core.eval(@__MODULE__, e.args[3]) : nothing catch; nothing end
        (k isa Real && !isinteger(k)) && push!(acc, e.args[2])
    end
    foreach(a -> radicands!(acc, a), e.args[2:end])
    acc
end
const DPTS = (RPTS..., range(-3.05, 5.05; length = 82)...)
function domain_check(f, F, var, pv)
    us = radicands!(Any[], f)
    isempty(us) && return nothing
    function indomain(x0)
        fv = ev(f, var, x0, true, pv)
        (fv === nothing || !isfinite(fv)) && return false
        all(us) do u
            w = ev(u, var, x0, true, pv)
            w !== nothing && isfinite(w) && (abs(imag(w)) > 1e-12 * max(1, abs(w)) || real(w) > 0)
        end
    end
    pts = Float64[]
    for x0 in DPTS
        indomain(x0) && push!(pts, x0)
        length(pts) == 2 && break
    end
    length(pts) == 2 || return nothing
    check0(f, F, var, pv, pts)
end
# each operation in Complex{BigFloat}, a zero imaginary part made +0
function evb(ex, vals)
    z = if ex isa Symbol
        haskey(vals, ex) ? vals[ex] : ex in (:π, :pi) ? big(π) : ex === :ℯ ? big(ℯ) : Core.eval(@__MODULE__, ex)
    elseif ex isa Number
        ex
    elseif ex isa Expr && ex.head === :call
        fn = ex.args[1] isa Symbol ? Core.eval(@__MODULE__, ex.args[1]) : ex.args[1]
        fn(map(a -> evb(a, vals), ex.args[2:end])...)
    else
        Core.eval(@__MODULE__, ex)
    end
    z isa Number || return z
    w = Complex{BigFloat}(z)
    iszero(imag(w)) ? Complex(real(w), big(0.0)) : w
end
function check_big(f, F, var, pv)
    setprecision(BigFloat, 256) do
        vals = Dict{Symbol,Any}(k => Complex{BigFloat}(v) for (k, v) in pv)
        vals[:I] = Complex{BigFloat}(im)
        h = big"1e-30"
        n = 0
        for x0 in (0.31, 0.57, 1.37, 2.71)
            at(t) = (d = copy(vals); d[var] = Complex{BigFloat}(t); d)
            fv, Fp, Fm = try (evb(f, at(big(x0))), evb(F, at(big(x0) + h)), evb(F, at(big(x0) - h))) catch; continue end
            all(v -> v isa Number && isfinite(v), (fv, Fp, Fm)) || continue
            abs((Fp - Fm) / (2h) - fv) <= big"1e-20" * max(1, abs(fv)) || return "wrong"
            (n += 1) == 2 && return "verified"
        end
        nothing
    end
end
function check1(f, F, var, pv)
    r = check0(f, F, var, pv, (0.31, 0.57))
    r == "verified" && return r
    realpt(x0) = try v = ev(f, var, x0, false, pv); v !== nothing && isfinite(v) && abs(imag(v)) <= 1e-12 catch; false end
    pts = Float64[x0 for x0 in RPTS if realpt(x0)]
    length(pts) >= 2 || return r
    r2 = check0(f, F, var, pv, pts[1:2])
    r2 == "unverified" ? r : r2
end
function check0(f, F, var, pv, xs)
    Fv(t) = isempty(pv) ? F(t) : F(var => t, pv...)
    for x0 in xs
        ok = nothing
        for cplx in (false, true)
            at(h) = try
                if !isexpr_answer(F)
                    (ev(f, var, x0, cplx, pv), complex(Fv(x0 + h)), complex(Fv(x0 - h)))
                else
                    (ev(f, var, x0, cplx, pv), ev(F, var, x0 + h, cplx, pv), ev(F, var, x0 - h, cplx, pv))
                end
            catch
                nothing
            end
            vals = at(1e-5)
            vals === nothing && continue
            any(isnothing, vals) && return "unverified"
            fv, Fp, Fm = vals
            all(isfinite, (fv, Fp, Fm)) || continue
            ok = abs((Fp - Fm) / 2e-5 - fv) <= 1e-4 * max(1, abs(fv))
            # (a mismatch at h = 1e-5 tried again at 1e-6 and 1e-7: integrands that change fast)
            if !ok
                for h in (1e-6, 1e-7)
                    v2 = at(h)
                    (v2 === nothing || any(isnothing, v2) || !all(isfinite, v2)) && continue
                    abs((v2[2] - v2[3]) / 2h - v2[1]) <= 1e-4 * max(1, abs(v2[1])) && (ok = true; break)
                end
            end
            break
        end
        ok === nothing && return "unverified"
        ok || return "wrong"
    end
    "verified"
end

end
