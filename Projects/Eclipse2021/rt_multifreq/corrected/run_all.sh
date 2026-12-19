#!/bin/bash
# All five frequencies, base and eclipse, with both fixes, two runs at a time.
# Steps run: 07:00-08:15 every 15 min. A retry fills in steps MATLAB failed to
# write.

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../../.." && pwd)"
export HERE ROOT MPLBACKEND=Agg
export PY=/home/chakras4/anaconda3/envs/eclipse/bin/python
mkdir -p "$HERE/logs"

names=()
for f in 12.2 10.5 12.0 13.5 15.5; do
    for n in eclipse_base eclipse; do
        # configs: the frequency ones with a new project name and shorter time list
        sed -e 's/\("project_name": *"[^"]*\)"/\1_fixed"/' \
            -e 's/"event": *"2021-12-04T06"/"event": "2021-12-04T07"/' \
            -e 's/"time_window": *240/"time_window": 90/' \
            -e 's/"time_gaps": *5,/"time_gaps": 15,/' \
            "$HERE/../rt2d_gitm_2021_${n}_${f}MHz.json" >"$HERE/rt2d_gitm_2021_${n}_${f}MHz_fixed.json"
        names+=("${n}_${f}MHz")
    done
done

run_one() {
    n="$1"
    cfg="$HERE/rt2d_gitm_2021_${n}_fixed.json"
    project=$(sed -n 's/.*"project_name": *"\([^"]*\)".*/\1/p' "$cfg")
    out="/home/chakras4/trace/outputs/$project/2021-12-04/fir/07/gitm"
    cd "$ROOT" || return 1
    for attempt in 1 2 3; do
        "$PY" "$HERE/run_fixed.py" -f "$cfg" </dev/null >"$HERE/logs/$n.attempt$attempt.log" 2>&1
        count=$(find "$out" -maxdepth 1 -name '*_rt.mat' 2>/dev/null | wc -l)
        echo "$(date +%T) $n attempt $attempt: $count/6 time steps"
        [ "$count" -eq 6 ] && return 0
    done
    echo "$n INCOMPLETE"
    return 1
}
export -f run_one

printf '%s\n' "${names[@]}" | xargs -P 2 -I{} bash -c 'run_one {}'
