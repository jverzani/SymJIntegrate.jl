# A control for the check: Rubi's own answers (from the library), checked the same way.
# Rubi's answers are verified by its authors (in Mathematica), so the ones this check
# doesn't verify measure the check's misses: mostly answers on another branch at the real
# points the check uses.
#
#   julia +1.13.4 --project=env_symj rubi_control.jl SAMPLE.jls results/rubi_1.tsv
#
# SAMPLE.jls is RischIntegrate-scans/scan120/sample.jls (the sample with Rubi's answers).
# Output lines are a worker's: R idx status 0 answer.
using Serialization
include(joinpath(@__DIR__, "check.jl"))
using .RubiCheck
P = deserialize(ARGS[1])
# Rubi's names in its answers that the check module doesn't have
for d in (:(hypergeom(a, b, z) = length(a) == 2 && length(b) == 1 ? _₂F₁(a..., b..., z) :
                                 length(a) == 1 && length(b) == 1 ? _₁F₁(a..., b..., z) :
                                 HypergeometricFunctions.pFq(Tuple(a), Tuple(b), z)),
          :(HypergeometricPFQ(a, b, z) = hypergeom(a, b, z)), :(lnGAMMA(z) = loggamma(z)))
    RubiCheck.eval(d)
end
open(ARGS[2], "w") do io
    println(io, "V\tRubi (its answers in the test suite)")
    for (i, p) in enumerate(P)
        f, v, A = p[3], p[4], p[6]
        st = try check(f, A, v) catch; "unverified" end
        println(io, join(("R", i, st, 0, replace(string(A), '\t' => ' ', '\n' => ' '), ""), '\t'))
    end
end
