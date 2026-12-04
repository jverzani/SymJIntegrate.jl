# The 2990-problem stratified sample of Rubi's test suite, as text (sample.tsv).
#
#   julia make_sample.jl LIBRARY.jls OUT.tsv
#
# How the sample was made (2026-11, in the RischIntegrate scans, ~/julia/RischIntegrate-scans):
#
# 1. The library: Rubi's integration test suite, the Maple-syntax files of
#    MapleSyntaxTestFiles.zip from https://rulebasedintegration.org, read by
#    rubi72k/convert.jl into 72,819 problems (file, line, integrand, variable, steps,
#    Rubi's answer), with Maple names made Julia's (arctan -> atan, ln -> log, Pi -> π,
#    GAMMA -> gamma); problems with abstract functions (f(x), Pq(x), ...) are left out.
# 2. The pool: the 69,144 problems Rubi itself integrates (its answer not Unintegrable or
#    CannotIntegrate).
# 3. Strata: Rubi's sections, the first three levels of the file path (182 sections).
#    Each gets max(5, its proportional share of 3000), capped at its size, scaled down so
#    the total stays near 3000; drawn with MersenneTwister(120). Weights N_h/n_h (section
#    size over sample size) estimate shares of the whole library.
#
# This function is that sampling (scan120/mksample.jl), kept here so the sample can be
# redrawn from the library; sample.tsv is its output, so the benchmark doesn't need the
# library (44 MB).
using Serialization, Random

function draw_sample(P; target = 3000, seed = 120)
    key(p) = join(split(p[1], "/")[1:min(3, end)], "/")
    pool = [i for i in eachindex(P) if !occursin(r"Unintegrable|CannotIntegrate", string(P[i][6]))]
    strata = Dict{String,Vector{Int}}()
    foreach(i -> push!(get!(strata, key(P[i]), Int[]), i), pool)
    alloc(s) = Dict(k => min(length(v), max(5, round(Int, s * length(v)))) for (k, v) in strata)
    s = target / length(pool)
    while sum(values(alloc(s))) > target
        s *= 0.995
    end
    A = alloc(s)
    rng = MersenneTwister(seed)
    ids, wts = Int[], Float64[]
    for k in sort(collect(keys(strata)))
        v, n = strata[k], A[k]
        for i in sort(shuffle(rng, v)[1:n])
            push!(ids, i); push!(wts, length(v) / n)
        end
    end
    ids, wts
end

if abspath(PROGRAM_FILE) == @__FILE__
    P = deserialize(ARGS[1])
    ids, wts = draw_sample(P)
    # columns: sample index, weight, Rubi file, line, variable, integrand (Julia syntax)
    open(ARGS[2], "w") do io
        println(io, "# Rubi stratified sample (seed 120): index, weight, file, line, variable, integrand")
        for (j, (i, w)) in enumerate(zip(ids, wts))
            file, line, f, v = P[i]
            println(io, join((j, w, file, line, v, string(f)), '\t'))
        end
    end
    println(length(ids), " problems written to ", ARGS[2])
end
