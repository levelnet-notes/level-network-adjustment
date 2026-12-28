#!/usr/bin/env bash
# Run only in the ephemeral CI display. Each PNG is a direct X11 screenshot.
set -eu
[[ "${GITHUB_ACTIONS:-}" == true && "${DISPLAY:-}" == :88 ]]
page=$1
[[ "$page" =~ ^m(0[1-9]|10)$ ]]
log="results/$page.txt"
test -s "$log"
title="MATLAB diary - $page.txt"
xterm -T "$title" -fa "DejaVu Sans Mono" -fs 15 -b 12 \
    -bg white -fg '#182c3a' -geometry 76x32+10+9 \
    -e tail -n +1 -f "$log" > /dev/null 2>&1 &
term=$!
trap 'kill "$term" 2>/dev/null || true' EXIT
for attempt in {1..30}; do
    if wmctrl -l | grep -Fq "$title"; then break; fi
    sleep 0.2
done
wmctrl -r "$title" -e 0,12,12,930,815
if wmctrl -l | grep -q 'MATLAB R'; then
    wmctrl -r 'MATLAB R' -e 0,972,32,-1,-1
fi
sleep 1
wmctrl -lG
scrot -z "results/$page.png"
