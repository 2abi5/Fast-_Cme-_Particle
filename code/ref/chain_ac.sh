#!/bin/bash
set -o pipefail
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/ref
log(){ echo "$(date '+%F %T') $*"; }
log "part C start (GPU 6)"; CUDA_VISIBLE_DEVICES=6 REF_GPU=0 python3 run_ref.py c 2>&1 | grep --line-buffered -v libtinfo || log "part C FAILED"
log "part A start (GPU 5)"; CUDA_VISIBLE_DEVICES=5 REF_GPU=0 python3 run_ref.py a 2>&1 | grep --line-buffered -v libtinfo || log "part A FAILED"
log "REF AC CHAIN DONE"
