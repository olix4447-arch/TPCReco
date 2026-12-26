#!/bin/bash
# 05_webgui_stop.sh - stops tpcWebGUI instances started by 04_webgui_start.sh (SIGTERM: the output file
# is closed properly). Usage: ./05_webgui_stop.sh [-p PORT]   (without -p: all)
source "$(dirname "$0")/shu_settings.sh"
PORT=""
while getopts "p:o:h" opt; do
    case $opt in
        p) PORT="$OPTARG" ;;
        o) OUTDIR="$OPTARG" ;;
        *) sed -n 2,3p "$0"; exit 1 ;;
    esac
done
shopt -s nullglob
# a finished process that the container does not reap stays as a zombie: kill -0 still succeeds for it
is_running() { local st; st=$(ps -o stat= -p "$1" 2>/dev/null) && [ -n "$st" ] && [[ "$st" != Z* ]]; }
PIDFILES=("$(gui_dir)"/pid/tpcWebGUI_${PORT:-*}.pid)
[ ${#PIDFILES[@]} -gt 0 ] || { echo "No tpcWebGUI running (no $(gui_dir)/pid/tpcWebGUI_*.pid files)."; exit 0; }
for f in "${PIDFILES[@]}"; do
    PID=$(cat "$f"); P=$(basename "$f" .pid); P=${P#tpcWebGUI_}
    if is_running "$PID" && grep -q tpcWebGUI "/proc/$PID/cmdline" 2>/dev/null; then
        kill -TERM "$PID"
        for i in $(seq 1 30); do is_running "$PID" || break; sleep 1; done
        is_running "$PID" && kill -KILL "$PID"
        echo "tpcWebGUI on port ${P} (PID ${PID}) stopped."
    else
        echo "tpcWebGUI on port ${P} is not running any more."
    fi
    rm -f "$f"
done
