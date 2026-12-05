# SymPy (through SymPyPythonCall), the parameters declared positive (as RischIntegrate's
# README table did). Problems go to SymPy as text (sympify), answers come back through
# SymPy's Julia printer (julia_code, strict = false), read as Julia. Parameters are
# renamed p_a, p_b, ... (SymPy's E, I, S, N, gamma, ... are names of its own), and back.
using SymPyPythonCall
const S = SymPyPythonCall.sympy

const TO_SYMPY = Dict(:Zeta => "zeta", :FresnelS => "fresnels", :FresnelC => "fresnelc", :Psi => "digamma",
                      :Li => "li")
const VARNAME = Ref(:x)
pstr(e::Integer) = e < 0 ? "($e)" : string(e)
function pstr(e::Symbol)
    e === :π && return "pi"
    e === :I && return "I"
    e === VARNAME[] && return string(e)
    "p_" * string(e)
end
function pstr(e::Expr)
    (e.head === :call) || throw(Unconverted("not a call: $e"))
    f, as = e.args[1], map(pstr, e.args[2:end])
    f === :^ && return "(" * join(as, " ** ") * ")"
    f in (:+, :*, :/) && return "(" * join(as, " $f ") * ")"
    f === :- && return length(as) == 1 ? "(-$(as[1]))" : "(" * join(as, " - ") * ")"
    # (Rubi's two-argument forms: the upper incomplete Γ(a, z) and Eₙ(z))
    f === :gamma && length(as) == 2 && return "uppergamma($(as[1]), $(as[2]))"
    f === :Ei && length(as) == 2 && return "expint($(as[1]), $(as[2]))"
    string(get(TO_SYMPY, f, string(f)), "(", join(as, ", "), ")")
end

function prepare(f, var)
    VARNAME[] = var
    s = pstr(f)
    ps = sort([string(p) for p in RubiCheck.freesyms(f) if p !== var])
    L = Dict{String,Any}("p_" * p => S.Symbol("p_" * p, positive = true) for p in ps)
    x = S.Symbol(string(var))
    L[string(var)] = x
    (S.sympify(s, locals = L), x)
end
solve(g, x) = S.integrate(g, x)
unevaluated(err) = false
function answer(out, f, var)
    occursin("Integral(", string(out)) && throw(Unevaluated("an unevaluated integral"))
    occursin(r"\bnan\b|\bzoo\b|\boo\b", string(out)) && throw(Unevaluated(string(out)))
    s = string(S.julia_code(out, strict = false))
    s = join(filter(l -> !startswith(l, "#"), split(s, '\n')), " ")
    # (Python syntax inside what the printer doesn't know: hyper's arguments)
    s = replace(s, "**" => "^", r"\bI\b" => "im", r"\be\b" => "ℯ", r"\bp_(\w+)" => s"\1")
    Meta.parse(s)
end
# SymPy's names in answers, numerically
for d in (:(fresnels(z) = FresnelS(z)), :(fresnelc(z) = FresnelC(z)), :(li(z) = Ei(log(z))),
          :(exp_polar(z) = exp(z)), :(atan2(y, x) = atan(y, x)), :(Heaviside(z) = real(z) >= 0 ? 1 : 0),
          :(hyper(a, b, z) = length(a) == 2 && length(b) == 1 ? _₂F₁(a..., b..., z) :         # (continued past |z| = 1)
                              length(a) == 1 && length(b) == 1 ? _₁F₁(a..., b..., z) :
                              HypergeometricFunctions.pFq(Tuple(a), Tuple(b), z)),
          :(elliptic_f(φ, m) = EllipticF(φ, m)), :(elliptic_e(φ, m) = EllipticE(φ, m)), :(elliptic_e(m) = EllipticE(m)),
          :(elliptic_k(m) = EllipticK(m)), :(elliptic_pi(n, φ, m) = EllipticPi(n, φ, m)), :(elliptic_pi(n, m) = EllipticPi(n, m)),
          :(lowergamma(a, z) = gamma(a) - gamma(a, z)), :(uppergamma(a, z) = gamma(a, z)),
          :(conjugate(z) = conj(z)))
    RubiCheck.eval(d)
end
versions() = [("SymPy", string(S.__version__)), ("SymPyPythonCall", string(pkgversion(SymPyPythonCall)))]
