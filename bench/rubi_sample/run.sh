#!/bin/sh
# Runs the sample on one or more systems, 4 workers each (problems k, k+4, k+8, ...),
# LIMIT seconds a problem, into results/SYSTEM_k.tsv:
#
#   ./run.sh LIMIT SYSTEM...        e.g. ./run.sh 60 risch symj giac sympy rssn
#
# Systems run one after another, so their times are comparable. Precompile each
# environment first (README.md).
cd "$(dirname "$0")"
LIMIT=$1; shift
mkdir -p results
for sys in "$@"; do
    echo "$(date '+%F %T') $sys start (load: $(uptime | sed 's/.*averages*: //'))"
    for k in 1 2 3 4; do
        julia +1.13.4 supervise.jl "$sys" $k 2990 4 "$LIMIT" "results/${sys}_$k.tsv" &
    done
    wait
    echo "$(date '+%F %T') $sys done"
done
