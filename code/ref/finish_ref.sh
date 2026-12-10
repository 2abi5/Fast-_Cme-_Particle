#!/bin/bash
# Waits for the b06 and d parts, then runs part A (re-locked code) and the summary. One marker at the end.
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/ref
log(){ echo "$(date '+%F %T') $*"; }
until grep -qE "REF BD CHAIN DONE|FAILED" chain_bd.log 2>/dev/null; do sleep 60; done
log "BD chain ended"; grep -hE "FAILED|CHAIN DONE" chain_bd.log
log "part A re-run start (GPU 5)"
CUDA_VISIBLE_DEVICES=5 REF_GPU=0 python3 run_ref.py a 2>&1 | grep --line-buffered -v libtinfo || log "part A FAILED AGAIN"
log "summary"
python3 run_ref.py summary 2>&1 | grep -v libtinfo
for f in rows_b03_*.jsonl rows_b06_*.jsonl rows_d_*.jsonl; do [ -f "$f" ] && echo "$f $(wc -l < $f) rows"; done
ls -1 A_RESULT.json C_RESULT.json REF_RESULT.json 2>/dev/null
log "ALL FOUR REF PARTS DONE"
