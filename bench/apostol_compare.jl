# SymJIntegrate against SymJ's old RischIntegrate extension on the 175 Apostol problems
# (bench/apostol_problems.jl): coverage and time, before removing the extension from SymJ.
# (It needs a SymJ from before SymJ #262, which removed the extension.)
#
#   julia --project=. bench/apostol_compare.jl [out.tsv]
#
# Configurations, all in one session (SymJIntegrate loads RischIntegrate, which loads
# SymJ's extension too):
#   ext       RischIntegrate.integrate(f, x): SymJ + RischIntegrate, the old extension
#   auto      SymJIntegrate.integrate(f, x): the default, method = :auto
#   auto_old  the same with risch_quick = 0: :auto before 2026-12 (SymJOSR first on what is
#             not rational)
#   risch     SymJIntegrate.integrate(f, x; method = :risch): the extension's algorithm
#             through this package's glue code (glue overhead, apart from the backends)
# The order of the configurations rotates from problem to problem, so each runs first,
# second, third and fourth equally often: machine load, and the compilation of the code they share,
# fall on each alike. Two passes: the first in a fresh session (compilation included; the
# loading of SymJOSR's rules, once per session, is timed apart), the second the same again.
# Answers are checked numerically (SymJOSR's _verify; an answer by cases: every branch).
#
# Output: one line per (pass, problem, configuration): pass, problem, config, position in
# the order, status, seconds, leaf count; then a summary.
using SymJ, SymJIntegrate
const S = SymJIntegrate.SymJOSR
const RI = SymJIntegrate.RischIntegrate
Base.get_extension(SymJ, :SymJRischIntegrateExt) === nothing &&
    error("SymJ's RischIntegrate extension is not loaded: nothing to compare against")
include(joinpath(@__DIR__, "apostol_problems.jl"))

out = length(ARGS) >= 1 ? ARGS[1] : nothing
io = out === nothing ? stdout : open(out, "w")

const CONFIGS = [
    "ext" => (f, v) -> RI.integrate(f, v),
    "auto" => (f, v) -> SymJIntegrate.integrate(f, v),
    "auto_old" => (f, v) -> SymJIntegrate.integrate(f, v; risch_quick = 0),
    "risch" => (f, v) -> SymJIntegrate.integrate(f, v; method = :risch),
]

X = S.X
ok1(r, f, v) = r isa Sym && !SymJ._hasfn(r, :Integral) && (try S._verify(subs(r, v => X), subs(f, v => X)) catch; false end)
verified(r, f, v) = r isa SymJ.Cases ? all(c -> ok1(c.second, f, v), r.cases) : ok1(r, f, v)
leaves(r) = r isa Sym ? S.leafcount(r) :
    r isa SymJ.Cases ? maximum((c.second isa Sym ? S.leafcount(c.second) : 0 for c in r.cases); init = 0) : 0

trules = @elapsed S.load_rules()
println("SymJOSR's rules loaded in ", round(trules, digits = 1), " s (once per session; not in the times below)")
flush(stdout)

rows = []
for pass in 1:2, (i, (f, v)) in enumerate(APOSTOL)
    k = length(CONFIGS)
    for j in 0:(k - 1)
        name, g = CONFIGS[mod(i + j, k) + 1]          # (rotated: problem i starts at config i mod k)
        t = time()
        r = try g(f, v) catch e; e isa InterruptException && rethrow(); e end
        dt = time() - t
        st = r isa Exception ? (r isa RI.NotElementary ? :notelementary :
                                isdefined(RI, :TimedOut) && r isa RI.TimedOut ? :timeout : :error) :
             verified(r, f, v) ? :verified : :wrong
        push!(rows, (pass = pass, i = i, config = name, pos = j + 1, st = st, t = dt, leaves = leaves(r)))
        println(io, join((pass, i, name, j + 1, st, round(dt, digits = 4), leaves(r)), '\t'))
        flush(io)
    end
end
out === nothing || close(io)

# summary
med(v) = isempty(v) ? NaN : sort(v)[cld(length(v), 2)]
println()
for pass in 1:2
    println("Pass $pass", pass == 1 ? " (fresh session: compilation included)" : " (compiled)")
    println("  config  verified  total s  median ms")
    for (name, _) in CONFIGS
        rs = filter(r -> r.pass == pass && r.config == name, rows)
        println("  ", rpad(name, 8), lpad(count(r -> r.st === :verified, rs), 8), lpad(round(sum(r -> r.t, rs), digits = 1), 9),
                lpad(round(1000med([r.t for r in rs]), digits = 1), 11))
    end
    # paired: auto against ext, problem by problem
    for other in ("auto", "auto_old", "risch")
        ts = [(only(filter(r -> r.pass == pass && r.i == i && r.config == "ext", rows)).t,
               only(filter(r -> r.pass == pass && r.i == i && r.config == other, rows)).t) for i in eachindex(APOSTOL)]
        ratio = med([b / a for (a, b) in ts if a > 0])
        println("  $other vs ext, per problem: median time ratio ", round(ratio, digits = 2),
                "; $other faster on ", count(((a, b),) -> b < a, ts), " of ", length(ts))
    end
end
# coverage differences (pass 2)
st(i, name) = only(filter(r -> r.pass == 2 && r.i == i && r.config == name, rows)).st
for other in ("auto", "auto_old", "risch"), (a, b) in (("ext", other), (other, "ext"))
    is = [i for i in eachindex(APOSTOL) if st(i, a) === :verified && st(i, b) !== :verified]
    isempty(is) && continue
    println("\nverified by $a, not by $b: ", length(is))
    for i in is
        println("  #", i, "  ", APOSTOL[i][1], "   ($b: ", st(i, b), ")")
    end
end
