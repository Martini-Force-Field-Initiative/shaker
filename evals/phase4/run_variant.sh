#!/bin/bash
# run_variant.sh MOL OUT VARIANT... | MOL OUT --resume: run_variant.py with the work environment (TMPDIR and caches
# under /local/pcardona/shaker_agent_work), its output appended to OUT/MOL.log. OUT must be an absolute path. Start it
# detached, e.g.
#   setsid nohup evals/phase4/run_variant.sh TPP /local/pcardona/shaker_agent_work/phase4/comparison2/one_proper \
#       one_proper_per_step > /dev/null 2>&1 < /dev/null &
source /local/pcardona/shaker_agent_work/env.sh
# No display: matplotlib draws off-screen, so a closed remote session can't end the run.
unset DISPLAY
export MPLBACKEND=Agg
mkdir -p "$2"
exec /local/pcardona/shaker/.venv/bin/python -u /local/pcardona/shaker/evals/phase4/run_variant.py \
    "$1" "$2" "${@:3}" >> "$2/$1.log" 2>&1
