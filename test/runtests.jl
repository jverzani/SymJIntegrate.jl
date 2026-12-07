using SymJ, SymJIntegrate
const SymJOSR = SymJIntegrate.SymJOSR
using SymJ: Sym, subs, N, PI, E, IM, ADD, MUL, POW, FN, NUMBER, kind
using SymJ: AbstractSymbolic, SymNumber, SymFunction, Assumptions, operation, Poly
using Test
const SF = SymJ.SpecialFunctionsSupport.SF
const RischIntegrate = SymJIntegrate.RischIntegrate
const ∫ = integrate

# the variables of SymJ's test files (included files run at global scope)
@syms x y z n a b c f() g()
fd(f, v; h = 1e-6) = (f(v + h) - f(v - h)) / (2h)

include("backends.jl")

# the definite-integral code moved from SymJ: its unit tests
@testset "definite integrals: helpers" begin
    # no zeros by bounds: 1 + x^2 sin(x)^2 ≥ 1 (SymPy #27139; was in SymJ's review.jl)
    @test isempty(SymJIntegrate._zeros_in(1 + x^2 * sin(x)^2, x, Sym(0), Sym(1)))
end

# SymJ's tests of its former RischIntegrate extension (removed in SymJ #262), with RischIntegrate alone (as SymJ had
# it) and with the default combination of the backends. SYMJINTEGRATE_SUITE = "risch",
# "auto", "both" (the default) or "none".
modes = get(ENV, "SYMJINTEGRATE_SUITE", "both")
for m in (modes == "both" ? (:risch, :auto) : modes == "none" ? () : (Symbol(modes),))
    @testset "SymJ's integration tests, method = :$m" begin
        # (no limit on RischIntegrate: these test answers, not times, and CI runners are slow,
        # compilation included in the limit)
        SymJIntegrate.with(SymJIntegrate._OPTS => SymJIntegrate.Options(method = m, risch_timeout = Inf)) do
            include("symj_suite.jl")
        end
    end
end
