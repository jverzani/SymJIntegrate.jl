# Which integrands' first RischIntegrate call still pays for compilation after its
# precompile workload (RischIntegrate's src/precompile.jl, step PC): candidates for that
# workload, or for this package's.
#
#   julia --project=. bench/risch_precompile_gaps.jl MODE SEED OUT.tsv
#
# MODE expr: RischIntegrate alone on Expr terms, as its workload calls it
#            (risch_integrate(f, :x; build, lift)): gaps there belong in its workload.
# MODE sym:  the same integrands as SymJ terms through SymJIntegrate.integrate(f, x;
#            method = :risch): the compilation for SymJ terms and the glue, on top.
# Integrands: the 175 Apostol problems (RischIntegrate's test/test_apostol.jl, parsed as
# source) and bench/risch_compile_candidates.txt (RUBI integrands that paid ≥ 2 s).
# Each integrand runs twice in a row, in a fresh session, in an order shuffled by SEED;
# first run minus second is the compilation it paid. Run several seeds: an integrand's
# smallest cost over them is what no other integrand compiles for it.
# Output: set, index, first s, second s, status, integrand.
const MODE, SEED, OUT = ARGS[1], parse(Int, ARGS[2]), ARGS[3]
using Random
# In sym mode SymJ is loaded before RischIntegrate, as `using SymJIntegrate` does: loaded
# after it, SymJ's methods (denominator(::Sym), iscall(::Relation), ...) invalidate
# RischIntegrate's precompiled code, and a first call recompiles for tens of seconds.
MODE == "sym" && using SymJ, SymJIntegrate
import RischIntegrate as RI
const LIMIT = 10.0

# the integrands, as (set, index, Expr, variable)
items = Tuple{String,Int,Any,Symbol}[]
src = Meta.parseall(read(joinpath(pkgdir(RI), "test", "test_apostol.jl"), String))
function findlist(e)
    e isa Expr || return nothing
    e.head === :(=) && e.args[1] === :apostol && return e.args[2]
    for a in e.args
        r = findlist(a); r === nothing || return r
    end
    nothing
end
for (i, t) in enumerate(findlist(src).args)
    push!(items, ("apostol", i, t.args[1], t.args[2]))
end
for (i, l) in enumerate(filter(l -> !startswith(l, '#') && !isempty(strip(l)), readlines(joinpath(@__DIR__, "risch_compile_candidates.txt"))))
    push!(items, ("rubi", i, Meta.parse(l), :x))
end

if MODE == "expr"
    expr_build = (op, args...) -> Expr(:call, nameof(op), args...)
    call(f, v) = RI.risch_integrate(f, v; build = expr_build, lift = identity, timeout = LIMIT)
    conv(f, v) = (f, v)
else
    function tosym(e)
        e isa Number && return Sym(e)
        e isa Symbol && return e in (:pi, :π) ? SymJ.PI : e === :ℯ ? SymJ.E : Sym(e)
        e isa Expr && e.head === :call || error("not a call: $e")
        f, args = e.args[1], map(tosym, e.args[2:end])
        f === :// && return args[1] / args[2]
        g = isdefined(SymJ, f) ? getfield(SymJ, f) : isdefined(Base, f) ? getfield(Base, f) : error("no function $f")
        g(args...)
    end
    call(f, v) = SymJIntegrate.integrate(f, v; method = :risch, risch_timeout = LIMIT)
    conv(f, v) = (tosym(f), Sym(v))
end

function timed(f, v)
    t = time()
    st = try
        call(f, v); "answer"
    catch e
        e isa InterruptException && rethrow()
        e isa RI.TimedOut ? "timeout" : e isa RI.NotElementary ? "notelementary" : "error"
    end
    time() - t, st
end

open(OUT, "w") do io
    for (set, i, e, v) in shuffle(Xoshiro(SEED), items)
        fv = try conv(e, v) catch; nothing end
        if fv === nothing
            println(io, join((set, i, -1, -1, "unconverted", e), '\t')); continue
        end
        t1, st = timed(fv...)
        t2, _ = timed(fv...)
        println(io, join((set, i, round(t1, digits = 4), round(t2, digits = 4), st, e), '\t'))
        flush(io)
    end
end
