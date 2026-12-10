#!/bin/bash
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/conf
for i in $(seq 1 150); do
  grep -q "finished confirm" confirm.log && break
  sleep 60
done
if ! grep -q "finished confirm" confirm.log; then
  echo "WARNING: the counted run has not reported finishing; part Q starts anyway"
fi
echo "main run rows: $(wc -l < rows_confirm_e60c09f3c1d7.jsonl)"
CONF_GPUS=2,3,4,5,6,7 CONF_PER_GPU=2 python -I run_q.py confirm > q.log 2>&1
echo "part Q exit: $?  rows: $(wc -l < rows_q_720fa49ceed9.jsonl 2>/dev/null || echo 0)"
tail -2 q.log
