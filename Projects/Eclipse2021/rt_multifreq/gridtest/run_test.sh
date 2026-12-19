#!/bin/bash
# 12.2 MHz, base and eclipse, on the evenly spaced grid. Only the steps
# 07:00-08:15 every 15 min are run; a retry fills in steps MATLAB failed to write.

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../../.." && pwd)"
PY=/home/chakras4/anaconda3/envs/eclipse/bin/python
export MPLBACKEND=Agg
mkdir -p "$HERE/logs"

# configs: the 12.2 MHz ones with a new project name and a shorter time list
for n in eclipse_base eclipse; do
    sed -e 's/\("project_name": *"[^"]*\)"/\1_gridfix"/' \
        -e 's/"event": *"2021-12-04T06"/"event": "2021-12-04T07"/' \
        -e 's/"time_window": *240/"time_window": 90/' \
        -e 's/"time_gaps": *5,/"time_gaps": 15,/' \
        "$HERE/../rt2d_gitm_2021_${n}_12.2MHz.json" >"$HERE/rt2d_gitm_2021_${n}_12.2MHz_gridfix.json"
done

run_one() {
    n="$1"
    cfg="$HERE/rt2d_gitm_2021_${n}_12.2MHz_gridfix.json"
    project=$(sed -n 's/.*"project_name": *"\([^"]*\)".*/\1/p' "$cfg")
    out="/home/chakras4/trace/outputs/$project/2021-12-04/fir/07/gitm"
    cd "$ROOT" || return 1
    for attempt in 1 2 3; do
        "$PY" "$HERE/run_gridfix.py" -f "$cfg" </dev/null >"$HERE/logs/$n.attempt$attempt.log" 2>&1
        count=$(find "$out" -maxdepth 1 -name '*_rt.mat' 2>/dev/null | wc -l)
        echo "$(date +%T) $n attempt $attempt: $count/6 time steps"
        [ "$count" -eq 6 ] && return 0
    done
    echo "$n INCOMPLETE"
    return 1
}

run_one eclipse_base &
p1=$!
run_one eclipse &
p2=$!
wait $p1 && wait $p2
