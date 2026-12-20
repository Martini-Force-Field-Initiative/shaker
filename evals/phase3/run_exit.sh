#!/bin/bash
# run_exit.sh MOL OUT [--resume]: run_exit.py with the work environment (TMPDIR and
# caches under /local/pcardona/shaker_agent_work), its output appended to OUT/MOL.log.
# OUT must be an absolute path. Start it detached, e.g.
#   setsid nohup evals/phase3/run_exit.sh 1MNA /local/pcardona/shaker_agent_work/phase3/exit \
#       > /dev/null 2>&1 < /dev/null &
source /local/pcardona/shaker_agent_work/env.sh
# No display: matplotlib draws off-screen, so a closed remote session (its X11
# forward) can't end the run.
unset DISPLAY
export MPLBACKEND=Agg
mkdir -p "$2"
exec /local/pcardona/shaker/.venv/bin/python -u /local/pcardona/shaker/evals/phase3/run_exit.py \
    "$1" "$2" "${@:3}" >> "$2/$1.log" 2>&1
