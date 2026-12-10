#!/bin/bash
# ROBUST_RULES.md chain: stage 1 (SIMEX + shape synthetic) -> summary -> stage 2 (real model G, only if the shape
# stop rule passed) -> report.  Resumable.
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/robust || exit 1
export ROBUST_GPUS=${ROBUST_GPUS:-0,1,2,3} ROBUST_PER_GPU=${ROBUST_PER_GPU:-2}
PY=/home/dmlab/Abinash/magnetograph_2HMI_converter/.venv-mag/bin/python
log() { echo "$(date '+%F %T') $*" >> chain.log; }
log "start (pid $$)"
for attempt in 1 2 3; do
  "$PY" -I run_robust.py stage1 >> stage1.log 2>&1 || log "stage1 attempt $attempt exited non-zero"
  "$PY" -I run_robust.py summary > summary.log 2>&1
  if "$PY" -I -c "import json,sys; sys.exit(0 if json.load(open('stage1_summary.json'))['complete'] else 1)"; then log "stage 1 complete"; break; fi
  log "stage 1 incomplete after attempt $attempt"
done
"$PY" -I run_robust.py stage2 >> stage2.log 2>&1 && log "stage 2 done" || log "stage 2 not run or failed (see stage2.log)"
"$PY" -I run_robust.py report > report.log 2>&1 && log "report written: ROBUST_RESULT.json" || log "report failed (see report.log)"
