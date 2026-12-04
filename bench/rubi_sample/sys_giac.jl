# Giac (through Giac.jl), the parameters assumed positive. Problems go to Giac as text and
# answers come back as text, read as Julia. Parameters are renamed p_a, p_b, ... (Giac's
# e and i are constants), and back in the answers.
using Giac

# Rubi's names as Giac's
const TO_GIAC = Dict(:log => "ln", :gamma => "Gamma", :Psi => "Psi", :Zeta => "Zeta", :polylog => "polylog")
gstr(e::Integer) = e < 0 ? "($e)" : string(e)
function gstr(e::Symbol)
    e === :π && return "pi"
    e === :I && return "i"
    e === VARNAME[] && return string(e)
    "p_" * string(e)
end
function gstr(e::Expr)
    (e.head === :call) || throw(Unconverted("not a call: $e"))
    f, as = e.args[1], map(gstr, e.args[2:end])
    f in (:+, :*, :/, :^) && return "(" * join(as, " $f ") * ")"
    f === :- && return length(as) == 1 ? "(-$(as[1]))" : "(" * join(as, " - ") * ")"
    f === :erfi && return "(-i*erf(i*$(as[1])))"
    f in (:FresnelS, :FresnelC, :Li) && throw(Unconverted("no Giac function for $f"))
    string(get(TO_GIAC, f, string(f)), "(", join(as, ", "), ")")
end
const VARNAME = Ref(:x)

function prepare(f, var)
    VARNAME[] = var
    s = gstr(f)
    ps = sort([string(p) for p in RubiCheck.freesyms(f) if p !== var])
    (s, string(var), ["p_" * p for p in ps])
end
function solve(s, v, ps)
    for p in ps
        giac_eval("assume($p > 0)")
    end
    try
        string(giac_eval("integrate($s, $v)"))
    finally
        for p in ps
            giac_eval("purge($p)")
        end
    end
end
unevaluated(err) = false
function answer(out, f, var)
    occursin(r"\bintegrate\(", out) && throw(Unevaluated("an unevaluated integral"))
    occursin(r"undef|infinity", out) && throw(Unevaluated(out))
    s = replace(out, r"\bln\(" => "log(", r"\bre\(" => "real(", r"\bim\(" => "imag(", r"\bpi\b" => "π", r"\bi\b" => "im", r"\bp_(\w+)" => s"\1")
    Meta.parse(s)
end
# Giac's names in answers, numerically
RubiCheck.eval(:(Gamma(z) = gamma(z)))
RubiCheck.eval(:(igamma(a, z) = gamma(a) - gamma(a, z)))  # Giac: the lower incomplete Γ
RubiCheck.eval(:(dilog(z) = polylog(2, 1 - z)))         # Giac: dilog(x) = Li₂(1 - x)
RubiCheck.eval(:(Heaviside(z) = real(z) >= 0 ? 1 : 0))
versions() = [("Giac.jl", string(pkgversion(Giac))), ("Giac", split(strip(string(giac_eval("version()")), '"'), r"[ ,]")[2])]
