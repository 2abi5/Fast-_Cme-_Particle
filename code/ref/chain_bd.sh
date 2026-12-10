#!/bin/bash
set -o pipefail
cd /home/dmlab/Abinash/parker_gate_transformer/br_censored/ref
export REF_GPUS=1,2,3,4 REF_PER_GPU=2
log(){ echo "$(date '+%F %T') $*"; }
for P in b03 b06 d; do
  log "ref $P start"; python3 run_ref.py run $P 2>&1 | grep --line-buffered -v libtinfo || { log "ref $P FAILED"; exit 1; }
done
log "REF BD CHAIN DONE"
