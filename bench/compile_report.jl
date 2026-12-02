# Which integrals pay for compilation, from bench/worker.jl's output: a call whose first
# run took over 1 s is run again in the same session, and the difference is about the
# compilation the first run paid. Large differences point to routes a precompile
# workload (this package's, or RischIntegrate's) does not cover.
#
#   julia --project=. bench/compile_report.jl path/to/results.tsv [threshold seconds, default 3]
#
# The first problem of each shard to take a route pays for it, so a single entry says
# "this route compiles"; several entries with the same functions say it more surely.
using SymJ, SymJOSR, SymJIntegrate
const S = SymJOSR
const JSON = S.JSON
const res = ARGS[1]
const TH = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 3.0

root = joinpath(S.rules_dir(), "tests")
cache = Dict{String,Dict{Int,Any}}()
tests(f) = get!(() -> Dict(t["id"] => t for t in JSON.parsefile(joinpath(root, f))["tests"]), cache, f)
X = S.X

rows = []
for l in eachline(res)
    c = split(l, '\t')
    length(c) >= 8 || continue
    t, t2 = tryparse(Float64, c[5]), tryparse(Float64, c[7])
    (t === nothing || t2 === nothing || t2 < 0) && continue
    push!(rows, (sys = String(c[1]), file = String(c[2]), id = parse(Int, c[3]), st = String(c[4]), t = t, t2 = t2,
                 compile = t - t2, answer = String(c[8])))
end
println(length(rows), " calls run twice (first run over 1 s)")
for sys in ("RISCH", "OSR")
    rs = sort!(filter(r -> r.sys == sys, rows); by = r -> -r.compile)
    big = filter(r -> r.compile >= TH, rs)
    println("\n== $sys: $(length(rs)) rerun; $(length(big)) with ≥ $TH s of compilation, ",
            round(sum(r -> r.compile, big; init = 0.0), digits = 1), " s in all")
    # by the functions of x in the integrand
    groups = Dict{Vector{Symbol},Vector{Any}}()
    for r in big
        u = try S.read_osr(tests(r.file)[r.id]["expression"]) catch; nothing end
        fns = u isa Sym ? sort!(collect(SymJIntegrate._fns_of!(Set{Symbol}(), u, X))) : Symbol[:unreadable]
        push!(get!(groups, fns, []), (r, u))
    end
    for (fns, v) in sort!(collect(groups); by = p -> -sum(q -> q[1].compile, p[2]))
        println("  functions ", isempty(fns) ? "(none: algebraic)" : join(fns, ", "), ": ", length(v), " calls, ",
                round(sum(q -> q[1].compile, v), digits = 1), " s")
        for (r, u) in first(v, 4)
            println("    ", rpad(string(round(r.t, digits = 1), " → ", round(r.t2, digits = 1), " s"), 18), r.st, "  ",
                    first(string(subs(u, X => Sym(:x))), 70), "   (", r.file, " #", r.id, ")")
        end
    end
end
