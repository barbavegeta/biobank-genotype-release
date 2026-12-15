#!/usr/bin/env bash
# Run a command once untimed (a warm-up: inputs read into the page cache, so every timed run starts alike), then
# REPEATS times, recording each run's wall time (bash's clock, to the millisecond).
#
#   bench_repeat.sh OUT_TSV REPEATS COMMAND FIELD...
#
# COMMAND is one bash command string, run with errexit and pipefail; any failure stops the benchmark.
# Writes one line per run to OUT_TSV: the FIELDs, the run number and the seconds, tab-separated.
# Exits 3, keeping no timings, if the runs disagree (slowest > 1.5 x fastest and > 1 s apart): something else
# held the machine, or it slept. The pipeline retries such a task.
set -euo pipefail
out=$1; repeats=$2; cmd=$3; shift 3
key=$(IFS=$'\t'; echo "$*")
rows=""
bash -euo pipefail -c "$cmd"
for run in $(seq 1 "$repeats"); do
    t0=$EPOCHREALTIME
    bash -euo pipefail -c "$cmd"
    t1=$EPOCHREALTIME
    rows+=$(LC_ALL=C awk -v k="$key" -v r="$run" -v a="$t0" -v b="$t1" 'BEGIN { printf "%s\t%d\t%.3f", k, r, b - a }')$'\n'
done
if ! printf '%s' "$rows" | LC_ALL=C awk -F'\t' '
        NR == 1 || $NF < lo { lo = $NF }
        NR == 1 || $NF > hi { hi = $NF }
        END { exit !(hi <= 1.5 * lo || hi - lo <= 1) }'; then
    echo "unstable timings for '$key' (machine busy or asleep):" >&2
    printf '%s' "$rows" >&2
    exit 3
fi
printf '%s' "$rows" > "$out"
