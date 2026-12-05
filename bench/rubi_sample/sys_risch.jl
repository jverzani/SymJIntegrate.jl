# RischIntegrate on Expr terms, as its own scans of the sample run it
import RischIntegrate as R
const OPTS = (build = (op, args...) -> Expr(:call, op isa Symbol ? op : nameof(op), args...), lift = identity)
# its special functions, numerically, in the check's module (sinhint, coshint, _₂F₁,
# _₁F₁ are defined there already)
RubiCheck.eval(:(import RischIntegrate))
for f in (:repolylog, :impolylog, :clausen, :clausen2, :rehyp2f1, :imhyp2f1)
    RubiCheck.eval(:($f(args...) = RischIntegrate.$f(args...)))
end
prepare(f, var) = (RubiCheck.fixI(f), var)
solve(g, v) = R.risch_integrate(g, v; OPTS...)
answer(out, f, var) = out                     # an Expr, or an IntegralWithRootSums (called)
unevaluated(err) = err isa R.NotElementary || err isa R.RischNotImplemented
versions() = [("RischIntegrate", string(pkgversion(R)))]
