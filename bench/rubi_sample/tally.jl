# The comparison table from results/SYSTEM_k.tsv (run.sh), as Markdown:
#
#   julia tally.jl [SYSTEM...] > results/table.md
#
# For each system: problems verified (of 2990), the weighted estimate of the share of the
# whole library (69,144 Rubi-integrable problems; weights N_h/n_h of each section, as
# RischIntegrate-scans/scan120/tally.jl), the other outcomes, the total time (a timeout
# counts its limit) and the median time of the verified answers; then the estimate by
# Rubi chapter.
using Printf
const HERE = @__DIR__
const SYSTEMS = isempty(ARGS) ? ["symj", "risch", "giac", "sympy", "rssn", "rubi"] : ARGS
const LABEL = Dict("symj" => "SymJIntegrate", "risch" => "RischIntegrate (`Expr` terms)", "giac" => "Giac",
                   "sympy" => "SymPy", "rssn" => "RSSN",
                   "rubi" => "Rubi's own answers (a control for the check)")

# the sample: index => (weight, chapter)
const SAMPLE = Dict{Int,Tuple{Float64,String}}()
for l in eachline(joinpath(HERE, "sample.tsv"))
    startswith(l, "#") && continue
    c = split(l, '\t')
    SAMPLE[parse(Int, c[1])] = (parse(Float64, c[2]), String(split(c[3], '/')[1]))
end
const N = length(SAMPLE)

function load(sys)
    rows, vers = Dict{Int,Tuple{String,Float64}}(), ""
    for k in 1:8
        f = joinpath(HERE, "results", "$(sys)_$k.tsv")
        isfile(f) || continue
        for l in eachline(f)
            c = split(l, '\t')
            c[1] == "V" && (vers = c[2])
            c[1] == "R" || continue
            rows[parse(Int, c[2])] = (String(c[3]), parse(Float64, c[4]))
        end
    end
    rows, vers
end
est(rows, idx) = (wv = sum((SAMPLE[i][1] for i in idx if rows[i][1] == "verified"); init = 0.0);
                  wa = sum((SAMPLE[i][1] for i in idx); init = 0.0); wa > 0 ? 100wv / wa : 0.0)
fmt_t(s) = s >= 60 ? @sprintf("%.0f min", s / 60) : @sprintf("%.0f s", s)

R = Dict(s => load(s) for s in SYSTEMS)
println("| System | Verified (of $N) | Est. % of library | Unevaluated | Wrong | Unverified | Timed out | Error | Total time | Median (verified) |")
println("|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
for s in SYSTEMS
    rows, _ = R[s]
    isempty(rows) && continue
    idx = collect(keys(rows))
    c(st...) = count(i -> rows[i][1] in st, idx)
    tv = sort([rows[i][2] for i in idx if rows[i][1] == "verified"])
    med = isempty(tv) ? NaN : tv[(end + 1) ÷ 2]
    @printf("| %s | %d (%.1f%%) | %.1f%% | %d | %d | %d | %d | %d | %s | %s |\n", LABEL[s], c("verified"),
            100c("verified") / N, est(rows, idx), c("unevaluated", "unconverted"), c("wrong"), c("unverified"),
            c("timeout"), c("error", "crash"), s == "rubi" ? "—" : fmt_t(sum(rows[i][2] for i in idx)),
            s == "rubi" ? "—" : med < 0.005 ? "< 0.005 s" : @sprintf("%.2f s", med))
    length(idx) < N && println("|  (", length(idx), " of $N done) |||||||||")
end
println()
chs = sort(unique(last.(values(SAMPLE))))
println("Estimated % of the library verified, by Rubi chapter (sample size):\n")
println("| Chapter | ", join((LABEL[s] for s in SYSTEMS), " | "), " |")
println("|:---|", repeat("---:|", length(SYSTEMS)))
for ch in chs
    idx = [i for (i, (_, c)) in SAMPLE if c == ch]
    vals = [(rows = R[s][1]; d = [i for i in idx if haskey(rows, i)]; isempty(d) ? "" : @sprintf("%.1f%%", est(rows, d))) for s in SYSTEMS]
    println("| ", ch, " (", length(idx), ") | ", join(vals, " | "), " |")
end
println("\nVersions: ", join(("$(LABEL[s]): $(R[s][2])" for s in SYSTEMS if !isempty(R[s][2])), "; "), ".")
