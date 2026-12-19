#!/bin/bash
# Run the unchanged run_eclipse.py for each JSON in this folder, two at a time.
# run_eclipse.py reuses finished time steps, so a retry only fills in the
# steps that MATLAB failed to write.

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
export HERE ROOT MPLBACKEND=Agg
export PY=/home/chakras4/anaconda3/envs/eclipse/bin/python

run_one() {
    n="$1"
    cfg="$HERE/rt2d_gitm_2021_$n.json"
    project=$(sed -n 's/.*"project_name": *"\([^"]*\)".*/\1/p' "$cfg")
    out="/home/chakras4/trace/outputs/$project/2021-12-04/fir/07/gitm"
    cd "$ROOT" || exit 1
    for attempt in 1 2 3; do
        "$PY" Projects/Eclipse2021/run_eclipse.py -f "$cfg" </dev/null >"$HERE/logs/$n.attempt$attempt.log" 2>&1
        count=$(find "$out" -maxdepth 1 -name '*_rt.mat' 2>/dev/null | wc -l)
        echo "$(date +%T) $n attempt $attempt: $count/48 time steps"
        [ "$count" -eq 48 ] && return 0
    done
    echo "$n INCOMPLETE"
    return 1
}
export -f run_one

printf '%s\n' "$@" | xargs -P 2 -I{} bash -c 'run_one {}'
