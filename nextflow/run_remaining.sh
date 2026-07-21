#!/bin/bash
# Resume: combined → pacbio_only → ont_only (sr_only already done)
set -euo pipefail

LOG="$HOME/trio_t2t/nextflow/queue_resumed.log"
NF="$HOME/tools/nextflow"
WDIR="$HOME/trio_t2t/nextflow"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

run_mode() {
    local mode=$1
    local logfile="$WDIR/run_${mode}.log"
    log "Starting mode: $mode"
    cd "$WDIR"
    "$NF" run main.nf --mode "$mode" --threads 32 -resume > "$logfile" 2>&1
    local rc=$?
    if [ $rc -eq 0 ]; then
        log "DONE: $mode completed successfully"
    else
        log "ERROR: $mode failed (exit $rc) — check $logfile"
    fi
    return $rc
}

log "Resuming pipeline: combined → pacbio_only → ont_only"

run_mode combined
run_mode pacbio_only
run_mode ont_only

log "All remaining pipeline modes complete"
