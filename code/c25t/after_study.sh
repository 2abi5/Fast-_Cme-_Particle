#!/bin/bash
# Counted synthetic study (C25T_RULES.md) -> completeness-checked summary -> the real follow-up fit, which
# real_c25t.stage_allowed refuses unless the counted study is complete and S1, S2 passed.
# Resumable: rerunning continues the counted study from its rows file (errored data sets run again).
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/c25t || exit 1
export C25T_GPUS=${C25T_GPUS:-4,5,6,7} C25T_PER_GPU=${C25T_PER_GPU:-1}
PY=/home/dmlab/Abinash/magnetograph_2HMI_converter/.venv-mag/bin/python
log() { echo "$(date '+%F %T') $*" >> study_chain.log; }
log "start (pid $$, GPUs $C25T_GPUS x $C25T_PER_GPU)"
if [ -e c25t_real_result.json ]; then log "c25t_real_result.json already exists: the real fit ran before; nothing to do"; exit 1; fi
for attempt in 1 2 3; do
  "$PY" -I study.py confirm >> confirm.log 2>&1 || log "confirm attempt $attempt exited non-zero (see confirm.log)"
  "$PY" -I study.py summary confirm > study_summary.log 2>&1 || log "summary attempt $attempt exited non-zero"
  if [ -f study_confirm_summary.json ]; then log "counted study complete (attempt $attempt)"; break; fi
  log "counted study incomplete after attempt $attempt"
done
if [ ! -f study_confirm_summary.json ]; then log "STOP: counted study still incomplete after 3 attempts; show the owner"; exit 1; fi
log "rules: $("$PY" -I -c "import json;d=json.load(open('study_confirm_summary.json'));print({k: d[k] for k in d if k[:2] in ('S1','S2','D1','D2','D3','D4') or k in ('stop','c_s','c_t','k_s','k_t')})" 2>/dev/null)"
if "$PY" -I real_c25t.py > real_c25t.log 2>&1; then
  log "real follow-up fit done: c25t_real_result.json"
else
  log "real follow-up fit not run (a refusal here is the rules working) or failed: $(grep -v libtinfo real_c25t.log | tail -1)"
fi
