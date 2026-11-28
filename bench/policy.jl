# Simulates dispatch policies for SymJIntegrate's `method = :auto` on a recorded run of
# both backends: SymJOSR's notes/risch-comparison/results.tsv (each problem run by
# SymJOSR and by RischIntegrate, 60 s limit, answers checked numerically).
#
#   julia --project=. bench/policy.jl path/to/results.tsv [path/to/rescore_out.tsv]
#
# A policy is an order of the backends per integrand; a problem is solved by the first
# backend in its order that verified, and costs the times of the backends tried up to it
# (a failure costs its time, a timeout 60 s).
using SymJ, SymJOSR, SymJIntegrate
const JSON = SymJOSR.JSON
const S = SymJOSR
const res = ARGS[1]
const rescore = length(ARGS) > 1 ? ARGS[2] : joinpath(dirname(res), "rescore_out.tsv")

root = joinpath(S.rules_dir(), "tests")
cache = Dict{String,Dict{Int,Any}}()
tests(f) = get!(() -> Dict(t["id"] => t for t in JSON.parsefile(joinpath(root, f))["tests"]), cache, f)

rows = Dict{Tuple{String,Int},Dict{String,Any}}()
for l in eachline(res)
    c = split(l, '\t')
    length(c) >= 7 || continue
    k = (String(c[2]), parse(Int, c[3]))
    d = get!(rows, k, Dict{String,Any}())
    d[c[1]] = (st = Symbol(c[4]), t = c[4] == "timeout" ? 60.0 : parse(Float64, c[5]), leaves = parse(Int, c[6]))
end
# RischIntegrate's piecewise answers re-checked branch by branch: all branches verified
if isfile(rescore)
    for l in eachline(rescore)
        c = split(l, '\t')
        length(c) >= 5 || continue
        k = (String(c[1]), parse(Int, c[2]))
        haskey(rows, k) && haskey(rows[k], "RISCH") || continue
        if length(c) >= 5 && c[4] == c[5] && c[4] != "0"
            r = rows[k]["RISCH"]
            rows[k]["RISCH"] = (st = :verified, t = r.t, leaves = r.leaves)
        end
    end
end

X = S.X
feat = Dict{Tuple{String,Int},Any}()
for k in keys(rows)
    u = try S.read_osr(tests(k[1])[k[2]]["expression"]) catch; nothing end
    u isa Sym || continue
    fns = SymJIntegrate._fns_of!(Set{Symbol}(), u, X)
    feat[k] = (rational = SymJIntegrate._isrational(u, X),
               trig = !isempty(intersect(fns, SymJIntegrate._TRIG_HYP)),
               leaves = S.leafcount(u),
               params = any(s -> !isequal(s, X), SymJ.free_symbols(u)),
               risch_first = SymJIntegrate.risch_first(u, X),
               section = first(k[1], 1))
end
ks = [k for k in keys(rows) if haskey(feat, k) && haskey(rows[k], "OSR") && haskey(rows[k], "RISCH")]
println(length(ks), " problems")

ok(r) = r.st === :verified
function run(order; risch_limit = Inf)
    solved, time, leaves = 0, 0.0, 0
    for k in ks
        for b in order(feat[k])
            r = rows[k][b]
            lim = b == "RISCH" ? risch_limit : Inf
            time += min(r.t, lim)
            if ok(r) && r.t <= lim
                solved += 1; leaves += r.leaves
                break
            end
        end
    end
    (solved = solved, hours = round(time / 3600, digits = 2), leaves = leaves)
end
RO, OR = ("RISCH", "OSR"), ("OSR", "RISCH")
policies = [
    "risch only" => f -> ("RISCH",),
    "osr only" => f -> ("OSR",),
    "risch, osr" => f -> RO,
    "osr, risch" => f -> OR,
    "risch first if rational" => f -> f.rational ? RO : OR,
    "risch_first (current)" => f -> f.risch_first ? RO : OR,
    "risch first if rational, no params" => f -> f.rational && !f.params ? RO : OR,
    "risch first if rational or (params, no trig)" => f -> f.rational || (f.params && !f.trig) ? RO : OR,
]
for (name, p) in policies
    println(rpad(name, 38), run(p))
end
println("\nwith a time limit on RischIntegrate, policy: risch first if rational")
for T in (2.0, 5.0, 10.0, 30.0)
    println(rpad("  limit $T s", 38), run(f -> f.rational ? RO : OR; risch_limit = T))
end

# by class: both verified; medians, and failure costs
med(v) = isempty(v) ? NaN : round(sort(v)[cld(length(v), 2)], digits = 3)
for (cname, sel) in ("rational" => f -> f.rational, "trig/hyp" => f -> f.trig,
                     "other, ≤ 20 leaves" => f -> !f.rational && !f.trig && f.leaves <= 20,
                     "other, > 20 leaves" => f -> !f.rational && !f.trig && f.leaves > 20)
    kk = [k for k in ks if sel(feat[k])]
    both = [k for k in kk if ok(rows[k]["OSR"]) && ok(rows[k]["RISCH"])]
    println("\n", cname, ": ", length(kk), " problems, both ", length(both),
            ", only osr ", count(k -> ok(rows[k]["OSR"]) && !ok(rows[k]["RISCH"]), kk),
            ", only risch ", count(k -> !ok(rows[k]["OSR"]) && ok(rows[k]["RISCH"]), kk))
    println("  both: median s osr ", med([rows[k]["OSR"].t for k in both]), ", risch ", med([rows[k]["RISCH"].t for k in both]),
            "; osr shorter ", count(k -> rows[k]["OSR"].leaves < rows[k]["RISCH"].leaves, both),
            ", risch shorter ", count(k -> rows[k]["OSR"].leaves > rows[k]["RISCH"].leaves, both))
    fail_osr = [rows[k]["OSR"].t for k in kk if !ok(rows[k]["OSR"])]
    fail_risch = [rows[k]["RISCH"].t for k in kk if !ok(rows[k]["RISCH"])]
    println("  failures: osr median ", med(fail_osr), " s, total ", round(sum(fail_osr; init = 0.0)), " s; risch median ", med(fail_risch),
            " s, total ", round(sum(fail_risch; init = 0.0)), " s, timeouts ", count(k -> rows[k]["RISCH"].st === :timeout, kk))
end
