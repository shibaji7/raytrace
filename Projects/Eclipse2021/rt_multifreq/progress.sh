#!/bin/bash
# Live progress of the multi-frequency runs. Read-only; Ctrl+C stops the display
# without touching the runs.

OUT=/home/chakras4/trace/outputs

bar() { # done total width
    local filled=$(($1 * $3 / $2)) i s=""
    for ((i = 0; i < $3; i++)); do
        if ((i < filled)); then s+="█"; else s+="░"; fi
    done
    printf '%s' "$s"
}

while true; do
    clear
    total=0
    printf 'Multi-frequency ray tracing   %s\n\n' "$(date +%T)"
    for f in 12.2 10.5 12.0 13.5 15.5; do
        for iono in base eclipse; do
            d="$OUT/Dec2021_gitm_${iono}_Modeled_${f}MHz"
            n=$(find "$d" -name '*_rt.mat' 2>/dev/null | wc -l)
            total=$((total + n))
            printf '%5s MHz %-8s %s %2d/48\n' "$f" "$iono" "$(bar "$n" 48 30)" "$n"
        done
    done
    printf '\n%-18s %s %d/480 (%d%%)\n' "TOTAL" "$(bar $total 480 30)" $total $((total * 100 / 480))
    if ((total >= 480)); then
        echo "All time steps written."
        break
    fi
    # measured: about 5.3 s per step overall with two runs at a time
    printf 'About %d min left\n' $((((480 - total) * 53 / 10 + 59) / 60))
    sleep 10
done
