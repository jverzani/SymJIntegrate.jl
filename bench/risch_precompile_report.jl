# Summarizes bench/risch_precompile_gaps.jl runs:
#
#   julia bench/risch_precompile_report.jl DIR [threshold s, default 0.25]
#
# reads DIR/expr_*.tsv and DIR/sym_*.tsv (one file per seed). For each integrand: its
# smallest compilation over the seeds (first run minus second; what no other integrand
# compiled for it), and whether its first run would miss :auto's quick try (0.5 s) while
# its second would not (the median over seeds).
const DIR = ARGS[1]
const TH = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : 0.25
const QUICK = 0.5
med(v) = sort(v)[cld(length(v), 2)]

function load(mode)
    d = Dict{Tuple{String,Int},Vector{Any}}()
    for f in filter(f -> startswith(f, mode * "_") && endswith(f, ".tsv"), readdir(DIR))
        for l in eachline(joinpath(DIR, f))
            c = split(l, '\t'; limit = 6)
            length(c) == 6 || continue
            t1, t2 = parse(Float64, c[3]), parse(Float64, c[4])
            t1 < 0 && continue
            push!(get!(d, (String(c[1]), parse(Int, c[2])), []), (t1 = t1, t2 = t2, st = c[5], e = c[6]))
        end
    end
    d
end

res = Dict(m => load(m) for m in ("expr", "sym"))
for m in ("expr", "sym")
    d = res[m]
    isempty(d) && continue
    nseeds = maximum(length, values(d))
    comp = Dict(k => minimum(max(r.t1 - r.t2, 0.0) for r in v) for (k, v) in d)
    missq = [k for (k, v) in d if med([r.t1 for r in v]) > QUICK && med([r.t2 for r in v]) <= QUICK]
    println("== $m: $(length(d)) integrands, $nseeds seeds")
    for set in ("apostol", "rubi")
        ks = [k for k in keys(d) if k[1] == set]
        isempty(ks) && continue
        println("  $set: ", length(ks), " integrands; ", count(k -> comp[k] >= TH, ks), " with ≥ $TH s of their own compilation (",
                round(sum(k -> comp[k], ks), digits = 1), " s in all); ",
                count(k -> k in missq, ks), " miss the quick try ($QUICK s) only on a first run")
    end
    big = sort!([k for k in keys(d) if comp[k] >= TH]; by = k -> -comp[k])
    for k in big
        v = d[k]
        println("    ", lpad(round(comp[k], digits = 2), 6), " s  ", rpad("$(k[1]) #$(k[2])", 13), rpad(first(v).st, 14),
                first(first(v).e, 90))
    end
end
# compilation for SymJ terms on top of RischIntegrate's own (sym minus expr)
if !isempty(res["expr"]) && !isempty(res["sym"])
    ce = Dict(k => minimum(max(r.t1 - r.t2, 0.0) for r in v) for (k, v) in res["expr"])
    cs = Dict(k => minimum(max(r.t1 - r.t2, 0.0) for r in v) for (k, v) in res["sym"])
    ks = sort!([k for k in keys(cs) if haskey(ce, k) && cs[k] - ce[k] >= TH]; by = k -> -(cs[k] - ce[k]))
    println("\n== sym minus expr: $(length(ks)) integrands with ≥ $TH s more for SymJ terms")
    for k in first(ks, 25)
        println("    ", lpad(round(cs[k] - ce[k], digits = 2), 6), " s  ", rpad("$(k[1]) #$(k[2])", 13), first(first(res["sym"][k]).e, 90))
    end
end
