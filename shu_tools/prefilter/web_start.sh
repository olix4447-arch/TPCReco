#!/bin/bash
# web_start.sh - event browser of the pre-filter results in the background.
# Usage: ./web_start.sh [-r RUNID] [-c CHUNK] [-p PORT]     (default: 20260820071526, chunk 1, port 8090)
#        ./web_start.sh -s [-p PORT]                        stop the browser of this port
RUNID="${RUNID:-20260820071526}"; CHUNK=1; PORT=8090; STOP=false
PDIR="$(cd "$(dirname "$0")" && pwd)"
: "${DATADIR:=/home/jovyan/HIgS_2026/E826_110}"
source "${PDIR}/../shu_settings.sh"
while getopts "r:c:p:sh" opt; do
    case $opt in r) RUNID="$OPTARG" ;; c) CHUNK="$OPTARG" ;; p) PORT="$OPTARG" ;; s) STOP=true ;; *) sed -n 2,4p "$0"; exit 1 ;; esac
done
WORK="$(gui_dir)/prefilter_web"; mkdir -p "$WORK" "$(gui_dir)/pid"
PIDFILE="$(gui_dir)/pid/prefilter_web_${PORT}.pid"
mine() { [ -f "$PIDFILE" ] && tr '\0' ' ' < "/proc/$(cat "$PIDFILE")/cmdline" 2>/dev/null | grep -q "prefilter_web.py .* ${PORT} "; }
if $STOP; then
    if mine; then PID="$(cat "$PIDFILE")"; kill "$PID"; for i in $(seq 40); do kill -0 "$PID" 2>/dev/null || break; sleep 0.25; done; echo "stopped (port ${PORT})"; else echo "no pre-filter browser on port ${PORT}"; fi
    rm -f "$PIDFILE"; exit 0
fi
mine && { echo "already running on port ${PORT}; stop it with: $0 -s -p ${PORT}"; exit 1; }
(exec 3<>"/dev/tcp/127.0.0.1/${PORT}") 2>/dev/null && { echo "ERROR: port ${PORT} is used by another program, choose another one (-p)"; exit 1; }
LOG="${WORK}/prefilter_web_${PORT}.log"
setsid nohup python3 "${PDIR}/prefilter_web.py" "$(run_dir "$RUNID")/prefilter_C${CHUNK}" "$PORT" "Run ${RUNID}, chunk ${CHUNK}, 8.26 MeV" > "$LOG" 2>&1 < /dev/null &
echo $! > "$PIDFILE"
for i in $(seq 60); do
    grep -q "^ready" "$LOG" && { cat "$LOG"; echo "address: https://<hub>${JUPYTERHUB_SERVICE_PREFIX:-/user/<user>/}proxy/${PORT}/"; exit 0; }
    mine || [ "$i" -lt 3 ] || break
    sleep 0.5
done
echo "ERROR: the browser did not start:"; cat "$LOG"; rm -f "$PIDFILE"; exit 1
