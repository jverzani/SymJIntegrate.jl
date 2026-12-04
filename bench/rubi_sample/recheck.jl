# Checks again the answers a run marked wrong or unverified, after a change to check.jl or
# to an adapter's numerical definitions (the answers are stored in full):
#
#   julia +1.13.4 --project=env_SYSTEM recheck.jl SYSTEM [REGEX]
#
# With REGEX, also the answers that match it, whatever their status (after a change to how
# a function in them is evaluated).
# rewrites results/SYSTEM_k.tsv in place (the old file kept as .bak) and prints what
# changed. Answers the worker couldn't read back ("answer not read") are left as they are.
const SYSTEM = ARGS[1]
const ALSO = length(ARGS) > 1 ? Regex(ARGS[2]) : nothing
struct Unconverted <: Exception
    msg::String
end
struct Unevaluated <: Exception
    msg::String
end
include(joinpath(@__DIR__, "check.jl"))
using .RubiCheck
include(joinpath(@__DIR__, "sys_$SYSTEM.jl"))

const PROBS = Dict{Int,Tuple{Any,Symbol}}()
for l in eachline(joinpath(@__DIR__, "sample.tsv"))
    startswith(l, "#") && continue
    c = split(l, '\t')
    PROBS[parse(Int, c[1])] = (Meta.parse(c[6]), Symbol(c[5]))
end

changes = Dict{Tuple{String,String},Int}()
for k in 1:4
    f = joinpath(@__DIR__, "results", "$(SYSTEM)_$k.tsv")
    isfile(f) || continue
    lines = readlines(f)
    for (j, l) in enumerate(lines)
        c = split(l, '\t')
        (c[1] == "R" && length(c) >= 6 && !isempty(c[5]) &&
         (c[3] in ("wrong", "unverified") || ALSO !== nothing && c[3] == "verified" && occursin(ALSO, c[5])) &&
         !startswith(c[6], "answer not read")) || continue
        fx, var = PROBS[parse(Int, c[2])]
        F = try Meta.parse(c[5]) catch; nothing end
        F === nothing && continue
        st = try check(fx, F, var) catch; "unverified" end
        st == c[3] && continue
        changes[(String(c[3]), st)] = get(changes, (String(c[3]), st), 0) + 1
        c[3] = st
        lines[j] = join(c, '\t')
    end
    cp(f, f * ".bak"; force = true)
    write(f, join(lines, '\n') * "\n")
end
for ((a, b), n) in sort(collect(changes))
    println("$SYSTEM: $a -> $b: $n")
end
isempty(changes) && println("$SYSTEM: no changes")
