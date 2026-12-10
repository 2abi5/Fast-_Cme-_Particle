#!/bin/bash
# Counted power check (C25_RULES.md rev. 1) -> completeness-checked summary -> stage 2 real fit, which
# real_c25.stage2_allowed refuses unless the counted run is complete and G1, G2 and G3 passed.
# Resumable: rerunning this script continues the counted run from its rows file (errored data sets run again).
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/c25 || exit 1
export CUDA_VISIBLE_DEVICES=7
PY=/home/dmlab/Abinash/magnetograph_2HMI_converter/.venv-mag/bin/python
log() { echo "$(date '+%F %T') $*" >> power_chain.log; }
log "start (pid $$)"
if [ -e c25_real_result.json ]; then log "c25_real_result.json already exists: stage 2 ran before; nothing to do"; exit 1; fi
for attempt in 1 2 3; do
  "$PY" -I power.py confirm >> confirm.log 2>&1 || log "confirm attempt $attempt exited non-zero (see confirm.log)"
  "$PY" -I power.py summary confirm > power_summary.log 2>&1 || log "summary attempt $attempt exited non-zero"
  if [ -f power_confirm_summary.json ]; then log "counted run complete (attempt $attempt)"; break; fi
  log "counted run incomplete after attempt $attempt: $(tail -1 power_summary.log)"
done
if [ ! -f power_confirm_summary.json ]; then log "STOP: counted run still incomplete after 3 attempts; show the owner"; exit 1; fi
log "gates: $("$PY" -I -c "import json;d=json.load(open('power_confirm_summary.json'));print({k: d[k] for k in d if k.startswith('G') or k in ('stop', 'read_values', 'critical_value_c', 'interval_factor_k', 'complete')})" 2>/dev/null)"
if "$PY" -I real_c25.py > real_c25.log 2>&1; then
  log "stage 2 done: c25_real_result.json"
else
  log "stage 2 not run (a refusal here is the rules working) or failed: $(grep -v libtinfo real_c25.log | tail -1)"
fi
