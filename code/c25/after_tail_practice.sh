#!/bin/bash
# Waits for the tail chain (after_gate.sh, PID 1923594) to finish, then runs the C25 practice power check on GPU 7.
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/c25 || exit 1
PY=/home/dmlab/Abinash/magnetograph_2HMI_converter/.venv-mag/bin/python
while kill -0 1923594 2>/dev/null; do sleep 30; done
echo "$(date '+%F %T') tail chain finished; practice starts" >> c25_chain.log
CUDA_VISIBLE_DEVICES=7 "$PY" -I power.py practice >> practice.log 2>&1
echo "$(date '+%F %T') practice exited with $?" >> c25_chain.log
