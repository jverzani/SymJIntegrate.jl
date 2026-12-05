# SymJ + SymJIntegrate (its default, method = :auto), the parameters assumed positive
# (as the check sets them, and as for SymPy)
import SymJ, SymJIntegrate, SymJOSR, RischIntegrate
const Sym = SymJ.Sym

# Rubi's names in the integrands as SymJ's (polylog(n, z) is li(n, z); Rubi's Li, the
# logarithmic integral, is Ei(log z))
const TO_SYMJ = Dict(:LambertW => :lambertw, :Zeta => :zeta, :Psi => :digamma, :Ei => :expinti,
                     :Si => :sinint, :Ci => :cosint, :Shi => :sinhint, :Chi => :coshint,
                     :FresnelS => :fresnels, :FresnelC => :fresnelc, :polylog => :li)
function tosym(e)
    e isa Integer && return Sym(e)
    e === :π && return SymJ.PI
    e === :I && return SymJ.IM
    e isa Symbol && return Sym(e)
    (e isa Expr && e.head === :call) || throw(Unconverted("not a call: $e"))
    f, args = e.args[1], map(tosym, e.args[2:end])
    f === :Li && return SymJ.apply_function(:expinti, Sym[log(args[1])])
    f === :Ei && length(args) == 2 && return SymJ.apply_function(:expint, args)      # Eₙ(z)
    f === :/ && return args[1] / args[2]
    g = get(TO_SYMJ, f, f)
    g in (:+, :-, :*, :^, :sqrt, :exp, :log) && return getfield(Base, g)(args...)
    haskey(SymJ.FUNCTION_RULES, g) || throw(Unconverted("no SymJ function for $f"))
    SymJ.apply_function(g, args)
end

function prepare(f, var)
    F, x = tosym(f), Sym(var)
    ps = sort([p for p in SymJ.free_symbols(F) if !isequal(p, x) && SymJ._isnamed(p)]; by = string)
    (F, x, [SymJ.Relation(:gt, p, SymJ.ZERO) for p in ps])
end
solve(F, x, assume) = SymJIntegrate.integrate(F, x; assume)
unevaluated(err) = err isa RischIntegrate.NotElementary || err isa RischIntegrate.RischNotImplemented ||
    err isa RischIntegrate.TimedOut

# an answer by cases: the case whose conditions hold at the parameter values of the check
function pick(cs, pv)
    vals = [Sym(k) => v for (k, v) in pv]
    holds(c) = try
        r = SymJ.subs(c, vals...)
        r isa Bool && return r
        l, rr = Float64(SymJ.N(r.lhs)), Float64(SymJ.N(r.rhs))
        r.op === :gt ? l > rr : r.op === :lt ? l < rr : r.op === :ge ? l >= rr : r.op === :le ? l <= rr :
            r.op === :eq ? l == rr : r.op === :ne ? l != rr : false
    catch
        false
    end
    for (conds, v) in cs.cases
        all(holds, conds) && return v
    end
    throw(Unevaluated("no case of the answer holds at the parameter values"))
end
function answer(out, f, var)
    out isa SymJ.Cases && (out = pick(out, RubiCheck.param_vals(f, var)))
    out isa RischIntegrate.IntegralWithRootSums && return out
    out isa Sym || throw(Unevaluated("an answer of type $(typeof(out))"))
    SymJ._has_node(out, t -> t.kind == SymJ.FN && t.name === :Integral) && throw(Unevaluated("an unevaluated integral"))
    Meta.parse(string(out))
end

# SymJ's names in answers, numerically
RubiCheck.eval(:(import RischIntegrate))
RubiCheck.eval(:(li(n, z) = polylog(n, z)))
RubiCheck.eval(:(reli(n, z) = real(polylog(n, z))))
RubiCheck.eval(:(fresnels(z) = FresnelS(z)))
RubiCheck.eval(:(fresnelc(z) = FresnelC(z)))
for k in 0:6
    RubiCheck.eval(:($(Symbol(:li, k))(z) = polylog($k, z)))
end
for k in 1:4
    RubiCheck.eval(:($(Symbol(:reli, k))(z) = real(polylog($k, z))))
end
for f in (:repolylog, :impolylog, :clausen, :clausen2, :rehyp2f1, :imhyp2f1)
    RubiCheck.eval(:($f(args...) = RischIntegrate.$f(args...)))
end
versions() = [(n, string(pkgversion(m))) for (n, m) in (("SymJ", SymJ), ("SymJIntegrate", SymJIntegrate),
                                                         ("SymJOSR", SymJOSR), ("RischIntegrate", RischIntegrate))]
