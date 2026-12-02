# Two configurations of a bench/worker.jl run, problem by problem: coverage, time and size.
#
#   julia bench/compare_configs.jl results.tsv [A B]       (default AUTO AUTO0)
#
# (Plain Julia: no packages. Times are each call's first run, compilation included; the
# order of the configurations alternated from problem to problem.)
res = ARGS[1]
A, B = length(ARGS) >= 3 ? (ARGS[2], ARGS[3]) : ("AUTO", "AUTO0")

rows = Dict{Tuple{String,String},Dict{String,Any}}()
for l in eachline(res)
    c = split(l, '\t')
    length(c) >= 7 && c[1] in (A, B) || continue
    rows[(c[2], c[3])] = get(rows, (c[2], c[3]), Dict{String,Any}())
    rows[(c[2], c[3])][c[1]] = (st = c[4], t = something(tryparse(Float64, c[5]), 0.0), leaves = parse(Int, c[6]),
                                backend = length(c) >= 9 ? strip(c[9]) : "")
end
ks = sort!([k for (k, d) in rows if haskey(d, A) && haskey(d, B)])
ok(r) = r.st == "verified"
med(v) = isempty(v) ? NaN : sort(v)[cld(length(v), 2)]
q(v, p) = isempty(v) ? NaN : sort(v)[clamp(round(Int, p * length(v)), 1, length(v))]
r2(x) = round(x, digits = 2)

println(length(ks), " problems\n")
println("config  verified  hours  median s  90th pct s   timeouts")
for c in (A, B)
    rs = [rows[k][c] for k in ks]
    println(rpad(c, 8), lpad(count(ok, rs), 8), lpad(r2(sum(r -> r.t, rs) / 3600), 7), lpad(round(med([r.t for r in rs]), digits = 3), 10),
            lpad(r2(q([r.t for r in rs], 0.9)), 12), lpad(count(r -> r.st == "timeout", rs), 11))
end

both = [k for k in ks if ok(rows[k][A]) && ok(rows[k][B])]
ta, tb = [rows[k][A].t for k in ks], [rows[k][B].t for k in ks]
println("\nper problem, all: median time ratio $A/$B ", r2(med([a / b for (a, b) in zip(ta, tb) if b > 0])),
        "; $A faster on ", count(((a, b),) -> a < b, zip(ta, tb)), ", $B faster on ", count(((a, b),) -> b < a, zip(ta, tb)))
la = [rows[k][A].leaves / max(rows[k][B].leaves, 1) for k in both]
println("solved by both (", length(both), "): leaves ", sum(k -> rows[k][A].leaves, both), " ($A) against ",
        sum(k -> rows[k][B].leaves, both), " ($B); median ratio ", r2(med(la)), "; $A longer on ", count(>(1), la),
        ", shorter on ", count(<(1), la), ", equal on ", count(==(1), la))
# by section (the first component of the file name)
println("\nby section: verified $A/$B, hours $A/$B")
for s in sort!(unique(first.(first.(ks), 1)))
    kk = [k for k in ks if first(k[1], 1) == s]
    println("  ", s, "  ", lpad(length(kk), 4), "   ", count(k -> ok(rows[k][A]), kk), "/", count(k -> ok(rows[k][B]), kk),
            "   ", r2(sum(k -> rows[k][A].t, kk) / 3600), "/", r2(sum(k -> rows[k][B].t, kk) / 3600))
end
for c in (A, B)
    bs = Dict{String,Int}()
    for k in ks
        ok(rows[k][c]) && (b = rows[k][c].backend; bs[b] = get(bs, b, 0) + 1)
    end
    println("\n$c answers by backend: ", join(("$b $n" for (b, n) in sort!(collect(bs); by = last, rev = true)), ", "))
end
for (a, b) in ((A, B), (B, A))
    kk = [k for k in ks if ok(rows[k][a]) && !ok(rows[k][b])]
    println("\nverified by $a, not by $b: ", length(kk))
    for k in first(kk, 12)
        println("  ", rpad(k[1] * " #" * k[2], 80), " $b: ", rows[k][b].st, " (", r2(rows[k][b].t), " s)")
    end
end
