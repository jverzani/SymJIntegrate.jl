# Runs worker.jl for one system on START:STEP:STOP, restarting it when a problem overruns
# LIMIT seconds (recorded as a timeout; the worker is killed, as some systems can't be
# interrupted) or the worker dies (a crash):
#
#   julia supervise.jl SYSTEM START STOP STEP LIMIT OUT
#
# (after RischIntegrate-scans/rubi72k/supervise72k_eh.jl). Runs `julia +1.13.4`.
const SYSTEM = ARGS[1]
const FIRST, STOP, STEP = parse(Int, ARGS[2]), parse(Int, ARGS[3]), parse(Int, ARGS[4])
const LIMIT, OUT = parse(Float64, ARGS[5]), ARGS[6]
const HERE = @__DIR__
const WORKER = joinpath(HERE, "worker.jl")
const ENVDIR = joinpath(HERE, "env_" * SYSTEM)
rm(OUT; force = true)
start = FIRST
while start <= STOP
    global start
    cmd = `julia +1.13.4 --project=$ENVDIR $WORKER $SYSTEM $start $STOP $STEP $OUT`
    proc = run(pipeline(cmd; stdout = OUT * ".stdout", stderr = OUT * ".stderr", append = true); wait = false)
    while true
        sleep(0.5)
        lines = isfile(OUT) ? readlines(OUT) : String[]
        last_s = findlast(l -> startswith(l, "S\t"), lines)
        last_r = findlast(l -> startswith(l, "R\t"), lines)
        if !isempty(lines) && lines[end] == "D" && process_exited(proc)
            start = STOP + 1
            break
        end
        current = (last_s !== nothing && (last_r === nothing || last_r < last_s)) ? split(lines[last_s], '\t') : nothing
        if current !== nothing && time() - parse(Float64, current[3]) > LIMIT
            kill(proc, Base.SIGKILL); wait(proc)
            i = parse(Int, current[2])
            open(io -> println(io, join(("R", i, "timeout", LIMIT, "", ""), '\t')), OUT, "a")
            start = i + STEP
            break
        elseif process_exited(proc)
            if current === nothing
                # (died before its first problem, or after its last)
                start = last_r === nothing ? STOP + 1 : parse(Int, split(lines[last_r], '\t')[2]) + STEP
                last_r === nothing && @warn "worker for $SYSTEM exited without a result; see $OUT.stderr"
            else
                i = parse(Int, current[2])
                open(io -> println(io, join(("R", i, "crash", 0, "", ""), '\t')), OUT, "a")
                start = i + STEP
            end
            break
        end
    end
end
