#!/bin/bash
# run_batch.sh MODEL OUT PROFILE MOL:FIRST_CPU [MOL:FIRST_CPU ...] [-- RUN_OPTIONS]
# One model's batch (phase4-plan.md Q): a local model is loaded first (run_model.py warm), the molecules run side by
# side, each on 12 CPUs from FIRST_CPU, and the model is unloaded when the last one ends, so the next local model has
# the GPU. A molecule whose folder exists is resumed instead (after a usage limit, an outage, or a stop). RUN_OPTIONS
# go to each new run (e.g. --variant one_proper_per_step). OUT must be an absolute path; each molecule's output goes to
# OUT/MOL.log, the batch's to OUT/batch.log. Opus needs CLAUDE_CLI (the path to claude). Start it detached, e.g.
#   setsid nohup evals/phase4/run_batch.sh gpt-oss /local/pcardona/shaker_agent_work/phase4/smoke/gpt-oss smoke \
#       GPC:16 2T:76 TPP:40 > /dev/null 2>&1 < /dev/null &
source /local/pcardona/shaker_agent_work/env.sh > /dev/null 2>&1
# No display: matplotlib draws off-screen, so a closed remote session can't end the run.
unset DISPLAY
export MPLBACKEND=Agg
PY="/local/pcardona/shaker/.venv/bin/python -u /local/pcardona/shaker/evals/phase4/run_model.py"
model=$1 out=$2 profile=$3
shift 3
specs=()
while [ $# -gt 0 ] && [ "$1" != "--" ]; do specs+=("$1"); shift; done
[ "$1" = "--" ] && shift
mkdir -p "$out"
log="$out/batch.log"
echo "[$(date -Is)] batch $model $profile: ${specs[*]}" >> "$log"
if [ "$model" != "opus" ]; then
    $PY warm "$model" >> "$log" 2>&1 || { echo "[$(date -Is)] warm-up failed" >> "$log"; exit 1; }
fi
for spec in "${specs[@]}"; do
    mol=${spec%%:*} first=${spec##*:}
    if [ -d "$out/$mol" ]; then
        $PY resume "$model" "$mol" "$out" >> "$out/$mol.log" 2>&1 &
    else
        $PY run "$model" "$mol" "$out" --profile "$profile" --cores "$first" "$@" >> "$out/$mol.log" 2>&1 &
    fi
done
wait
if [ "$model" != "opus" ]; then
    $PY unload "$model" >> "$log" 2>&1
fi
echo "[$(date -Is)] batch $model done" >> "$log"
