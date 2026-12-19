#!/bin/bash
# Same runs as run_all.sh (both fixes), but 06:30-09:00 every 5 min, into *_dense folders.
# killall is shimmed out so parallel runs do not kill each other's (or anyone's)
# MathWorks service, and MATLAB crash dumps go to logs/matlab_dense.
# run_dense.py loads only the 31 GITM steps needed, to keep memory low.
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../../.." && pwd)"
export HERE ROOT MPLBACKEND=Agg MATLAB_LOG_DIR="$HERE/logs/matlab_dense"
export PY=/home/chakras4/anaconda3/envs/eclipse/bin/python
mkdir -p "$MATLAB_LOG_DIR" "$HERE/logs/shim"
printf '#!/bin/sh\nexit 0\n' >"$HERE/logs/shim/killall"
chmod +x "$HERE/logs/shim/killall"
export PATH="$HERE/logs/shim:$PATH"

names=()
for f in 13.5 12.2 12.0 10.5 15.5; do
    for n in eclipse_base eclipse; do
        sed -e 's/\("project_name": *"[^"]*\)"/\1_dense"/' \
            -e 's/"event": *"2021-12-04T06"/"event": "2021-12-04T06:30"/' \
            -e 's/"time_window": *240/"time_window": 155/' \
            "$HERE/../rt2d_gitm_2021_${n}_${f}MHz.json" >"$HERE/logs/rt2d_gitm_2021_${n}_${f}MHz_dense.json"
        [ "${SKIP:-}" = "${n}_${f}MHz" ] || names+=("${n}_${f}MHz")
    done
done

run_one() {
    n="$1"
    cfg="$HERE/logs/rt2d_gitm_2021_${n}_dense.json"
    project=$(sed -n 's/.*"project_name": *"\([^"]*\)".*/\1/p' "$cfg")
    cd "$ROOT" || return 1
    for attempt in 1 2 3; do
        "$PY" -B "$HERE/run_dense.py" -f "$cfg" </dev/null >"$HERE/logs/${n}_dense.attempt$attempt.log" 2>&1
        count=$(find "/home/chakras4/trace/outputs/$project" -name '*_rt.mat' 2>/dev/null | wc -l)
        echo "$(date +%T) $n attempt $attempt: $count/31 time steps"
        [ "$count" -eq 31 ] && return 0
    done
    echo "$n INCOMPLETE"
    return 1
}
export -f run_one

printf '%s\n' "${names[@]}" | xargs -P "${NPAR:-6}" -I{} bash -c 'run_one {}'
