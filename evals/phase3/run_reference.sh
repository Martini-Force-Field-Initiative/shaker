#!/bin/bash
# run_reference.sh MOL OUT CPU [--analyse]: run_reference.py with the work environment, its output
# appended to OUT/MOL.log. OUT must be an absolute path. Start it detached, e.g.
#   setsid nohup evals/phase3/run_reference.sh NAPH /local/pcardona/shaker_agent_work/phase3/reference 88 \
#       > /dev/null 2>&1 < /dev/null &
source /local/pcardona/shaker_agent_work/env.sh
# No display: matplotlib draws off-screen, so a closed remote session (its X11
# forward) can't end the run.
unset DISPLAY
export MPLBACKEND=Agg
mkdir -p "$2"
exec /local/pcardona/shaker/.venv/bin/python -u /local/pcardona/shaker/evals/phase3/run_reference.py \
    "$1" "$2" "${@:3}" >> "$2/$1.log" 2>&1
