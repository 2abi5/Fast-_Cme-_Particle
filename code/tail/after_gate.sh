#!/bin/bash
# Counted synthetic check -> summary -> real tail fit (real_tail.py refuses unless G1 and G2 passed).
# Resumable: rerunning this script continues the counted run from its rows file.
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/tail || exit 1
export CUDA_VISIBLE_DEVICES=7
PY=/home/dmlab/Abinash/magnetograph_2HMI_converter/.venv-mag/bin/python
log() { echo "$(date '+%F %T') $*" >> after_gate.log; }
log "start (pid $$)"
if ! "$PY" -I gate_tail.py confirm >> confirm.log 2>&1; then log "confirm FAILED, see confirm.log"; exit 1; fi
log "confirm finished"
if ! "$PY" -I gate_tail.py summary confirm > gate_summary.log 2>&1; then log "summary FAILED, see gate_summary.log"; exit 1; fi
log "summary written: $("$PY" -I -c "import json;d=json.load(open('gate_confirm_summary.json'));print({k: d[k] for k in d if k.startswith('G') or k == 'stop'})" 2>/dev/null)"
if "$PY" -I real_tail.py > real_tail.log 2>&1; then log "real tail fit done: real_tail_result.json"; else log "real tail fit STOPPED or FAILED, see real_tail.log"; fi
