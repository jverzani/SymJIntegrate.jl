# Reads "file<TAB>id" lines (OSR test problems); for each prints START, then an OSR line
# and a RISCH line, each run through SymJIntegrate.integrate(u, x; method = :osr / :risch)
# with both backends' time limits at LIMIT seconds (ENV BENCH_LIMIT, default 30):
#   sys file id status seconds leafcount seconds2 answer
# status: verified, wrong, unevaluated (no answer), notelementary, timeout.
# seconds2: a second run of the same integral, when the first took over 1 s (not out of
# time): seconds - seconds2 is about the compilation the first run paid (-1: not rerun).
using SymJ, SymJOSR, SymJIntegrate
const S = SymJOSR
const RI = SymJIntegrate.RischIntegrate
const JSON = S.JSON
const LIMIT = parse(Float64, get(ENV, "BENCH_LIMIT", "30"))
const root = joinpath(S.rules_dir(), "tests")
const X = S.X
const cache = Dict{String,Dict{Int,Any}}()
tests(f) = get!(() -> Dict(t["id"] => t for t in JSON.parsefile(joinpath(root, f))["tests"]), cache, f)
clean(s) = first(replace(string(s), '\t' => ' ', '\n' => ' '), 400)
ok1(r, u) = r isa Sym && !SymJ._hasfn(r, :Integral) && (try S._verify(r, u) catch; false end)
verified(r, u) = r isa SymJ.Cases ? all(c -> ok1(c.second, u), r.cases) : ok1(r, u)
leaves(r) = r isa Sym ? S.leafcount(r) : r isa SymJ.Cases ? maximum((c.second isa Sym ? S.leafcount(c.second) : 0 for c in r.cases); init = 0) : 0
call(u, m) = integrate(u, X; method = m, timeout = LIMIT, risch_timeout = LIMIT, check = false)
function run(u, m)
    t = time()
    r = try call(u, m) catch e; e isa InterruptException && rethrow(); e end
    dt = time() - t
    st = r isa RI.TimedOut || (r isa Exception && dt >= LIMIT) ? :timeout :
         r isa RI.NotElementary ? :notelementary : r isa Exception ? :unevaluated :
         verified(r, u) ? :verified : :wrong
    dt2 = -1.0
    if dt > 1.0 && st !== :timeout
        t = time(); try call(u, m) catch end; dt2 = time() - t
    end
    (st, dt, leaves(r), dt2, r isa Exception ? first(sprint(showerror, r), 120) : r)
end
# warm up both
run(X^2 * exp(X), :osr); run(X^2 * exp(X), :risch)
println("READY"); flush(stdout)
for line in eachline(stdin)
    f, id = split(line, '\t'); id = parse(Int, id)
    u = try S.read_osr(tests(f)[id]["expression"]) catch; nothing end
    println("START\t$f\t$id"); flush(stdout)
    for (sys, m) in (("OSR", :osr), ("RISCH", :risch))
        if u === nothing
            println("$sys\t$f\t$id\terror\t0\t0\t-1\tunreadable")
        else
            st, dt, l, dt2, r = run(u, m)
            println("$sys\t$f\t$id\t$st\t$(round(dt, digits = 3))\t$l\t$(round(dt2, digits = 3))\t$(clean(r))")
        end
        flush(stdout)
    end
end
