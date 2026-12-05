# RSSN (a Rust CAS) through its Julia bindings, v0.3.0 from the GitHub release archive (not
# registered; see README.md). Problems go to RSSN as text, integral(f, x), reduced by
# compute; answers come back as text, read as Julia (after SymJ's bench/cas/worker_rssn.jl,
# SymJ PR #256). RSSN has no assumptions; parameters are renamed p_a, ... (RSSN's E, I and
# pi are constants), and back. An answer still containing integral( is unevaluated.
using RSSN
const SESSION = Session()

const VARNAME = Ref(:x)
rstr(e::Integer) = e < 0 ? "($e)" : string(e)
function rstr(e::Symbol)
    e === :π && return "pi"
    e === :I && return "I"
    e === VARNAME[] && return string(e)
    "p_" * string(e)
end
function rstr(e::Expr)
    (e.head === :call) || throw(Unconverted("not a call: $e"))
    f, as = e.args[1], map(rstr, e.args[2:end])
    f in (:+, :*, :/, :^) && return "(" * join(as, " $f ") * ")"
    f === :- && return length(as) == 1 ? "(-$(as[1]))" : "(" * join(as, " - ") * ")"
    string(f === :log ? "ln" : f === :LambertW ? "lambertw" : f, "(", join(as, ", "), ")")
end

function prepare(f, var)
    VARNAME[] = var
    (parse_term(SESSION, "integral(" * rstr(f) * ", $var)"),)
end
solve(t) = RSSN.text(compute(t).term)
unevaluated(err) = false
function answer(out, f, var)
    occursin(r"\bintegral\(", out) && throw(Unevaluated("an unevaluated integral"))
    occursin(r"\b(undefined|nan|zoo)\b", out) && throw(Unevaluated(out))
    s = replace(out, r"\bln\(" => "log(", r"\bE\b" => "ℯ", r"\bpi\b" => "π", r"\bI\b" => "im", r"\boo\b" => "Inf",
                r"\bp_(\w+)" => s"\1")
    Meta.parse(s)
end
# RSSN's names in answers, numerically
RubiCheck.eval(:(ei(z) = Ei(z)))
RubiCheck.eval(:(li(z) = Ei(log(z))))
RubiCheck.eval(:(fresnels(z) = FresnelS(z)))
RubiCheck.eval(:(fresnelc(z) = FresnelC(z)))
versions() = [("RSSN", string(pkgversion(RSSN)))]
