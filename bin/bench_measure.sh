#!/usr/bin/env bash
# bench_repeat.sh with CPU time and peak memory: run a command once untimed (a warm-up: inputs read into the page
# cache, so every timed run starts alike), then REPEATS times, each under GNU time.
#
#   bench_measure.sh OUT_TSV REPEATS COMMAND FIELD...
#
# COMMAND is one bash command string, run with errexit and pipefail; any failure stops the benchmark.
# Writes one line per run to OUT_TSV: the FIELDs, the run number, wall seconds (bash's clock, to the millisecond),
# CPU seconds (user + system, every process of the command) and peak resident memory in KiB. GNU time reports the
# peak of the command's largest single process, not the sum over a pipeline's processes.
# Exits 3, keeping no timings, if the runs disagree (slowest > 1.5 x fastest and > 1 s apart): something else
# held the machine, or it slept. The pipeline retries such a task.
set -euo pipefail
out=$1; repeats=$2; cmd=$3; shift 3
gnu_time=${GNU_TIME:-/opt/conda/bin/time}
key=$(IFS=$'\t'; echo "$*")
usage=$(mktemp)
trap 'rm -f "$usage"' EXIT
rows=""
bash -euo pipefail -c "$cmd"
for run in $(seq 1 "$repeats"); do
    t0=$EPOCHREALTIME
    "$gnu_time" -f '%U %S %M' -o "$usage" bash -euo pipefail -c "$cmd"
    t1=$EPOCHREALTIME
    read -r user sys rss < "$usage"
    rows+=$(LC_ALL=C awk -v k="$key" -v r="$run" -v a="$t0" -v b="$t1" -v u="$user" -v s="$sys" -v m="$rss" \
        'BEGIN { printf "%s\t%d\t%.3f\t%.2f\t%d", k, r, b - a, u + s, m }')$'\n'
done
if ! printf '%s' "$rows" | LC_ALL=C awk -F'\t' -v col=$(( $# + 2 )) '
        NR == 1 || $col < lo { lo = $col }
        NR == 1 || $col > hi { hi = $col }
        END { exit !(hi <= 1.5 * lo || hi - lo <= 1) }'; then
    echo "unstable timings for '$key' (machine busy or asleep):" >&2
    printf '%s' "$rows" >&2
    exit 3
fi
printf '%s' "$rows" > "$out"
