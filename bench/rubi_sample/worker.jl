# One system on the sample problems START:STEP:STOP, appending to OUT:
#
#   julia --project=env_SYSTEM worker.jl SYSTEM START STOP STEP OUT
#
# SYSTEM picks the adapter sys_SYSTEM.jl, which defines
#   prepare(f, var) -> the problem in the system's terms (not timed; Unconverted when it can't),
#   solve(g, v)     -> the system's answer (timed),
#   answer(out, f, var) -> the answer as an Expr for the check (not timed; Unevaluated when
#                      the system returned the integral unevaluated),
#   unevaluated(err) -> whether an exception means "no antiderivative found" (NotElementary,
#                      not implemented) rather than an error,
#   versions()      -> [(name, version)].
# Lines: "S idx time" when a problem starts (for the supervisor), then
# "R idx status seconds answer message", status one of verified, wrong, unverified,
# unevaluated, unconverted, error; "D" when done. The supervisor adds timeout and crash.
const SYSTEM = ARGS[1]
const START, STOP, STEP = parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4])
const OUT = ARGS[5]

struct Unconverted <: Exception
    msg::String
end
struct Unevaluated <: Exception
    msg::String
end

include(joinpath(@__DIR__, "check.jl"))
using .RubiCheck
include(joinpath(@__DIR__, "sys_$SYSTEM.jl"))

# the problems: (index, integrand, variable)
const PROBS = map(filter(l -> !startswith(l, "#"), readlines(joinpath(@__DIR__, "sample.tsv")))) do l
    c = split(l, '\t')
    (parse(Int, c[1]), Meta.parse(c[6]), Symbol(c[5]))
end

# (answers in full, so that they can be checked again: recheck.jl)
clean(s; n = 300) = first(replace(string(s), r"\s+" => " ", '\t' => ' '), n)

open(OUT, "a") do io
    START <= STEP && println(io, "V\t", join(("$n $v" for (n, v) in versions()), "; "))
    for k in START:STEP:min(STOP, length(PROBS))
        i, f, var = PROBS[k]
        println(io, "S\t$i\t", time()); flush(io)
        st, dt, ans, msg = "", 0.0, "", ""
        g = try prepare(f, var) catch err; err end
        if g isa Exception
            st, msg = g isa Unconverted ? "unconverted" : "error", sprint(showerror, g)
        else
            t0 = time()
            out = try solve(g...) catch err; err isa InterruptException && rethrow(); err end
            dt = time() - t0
            if out isa Exception
                st, msg = unevaluated(out) ? "unevaluated" : "error", sprint(showerror, out)
            else
                F = try answer(out, f, var) catch err; err end
                if F isa Unevaluated
                    st, msg = "unevaluated", F.msg
                elseif F isa Exception
                    st, msg, ans = "unverified", "answer not read: " * sprint(showerror, F), clean(out; n = 100_000)
                else
                    st = try check(f, F, var) catch; "unverified" end
                    ans = clean(F; n = 100_000)
                end
            end
        end
        println(io, join(("R", i, st, round(dt; digits = 4), ans, clean(msg)), '\t'))
        flush(io)
    end
    println(io, "D")
end
