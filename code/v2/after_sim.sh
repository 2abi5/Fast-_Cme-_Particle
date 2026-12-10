#!/bin/bash
# Runs once, detached.  Approved by the owner on 2026-11-28 (REAL_DATA_RULES.md, section 7):
# wait for the simulation, apply conditions (a) to (c), and only then test, lock and run the real data.
# Every step is logged to after_sim.log; any failure stops everything after it.
set -u
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/v2 || exit 1
PY=/home/dmlab/Abinash/magnetograph_2HMI_converter/.venv-mag/bin/python
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=4
log() { echo "$(date -u +%FT%TZ) $*" >> after_sim.log; }

log "waiting for the simulation (PID 409331)"
while ps -p 409331 -o args= 2>/dev/null | grep -q 'sim_checks.py 100'; do sleep 60; done
log "simulation process ended"

if ! CUDA_VISIBLE_DEVICES= "$PY" -I auto_gate.py rows_simchecks_5000_1bbdc07de2a2.jsonl >> after_sim.log 2>&1; then
    log "STOP: simulation incomplete or a condition failed; nothing was run (see SIM_CHECK_RESULT.md)"; exit 1
fi
log "conditions (a) to (c) hold"

if ! CUDA_VISIBLE_DEVICES=5 "$PY" -m pytest -q -p no:cacheprovider test_real.py >> after_sim.log 2>&1; then
    log "STOP: a test failed; nothing was locked or run"; exit 1
fi
log "tests passed"

if ! "$PY" -I make_lock.py >> after_sim.log 2>&1; then
    log "STOP: locking failed; nothing was run"; exit 1
fi
log "locked"

if ! CUDA_VISIBLE_DEVICES=5 "$PY" -I real_data.py run >> after_sim.log 2>&1; then
    log "STOP: the real run did not finish (see REAL_DATA_ATTEMPTS.log and real_partial.jsonl)"; exit 1
fi
log "real run finished"

"$PY" -I real_report.py >> after_sim.log 2>&1 && log "report written: REAL_RESULT.md"
log "done"
