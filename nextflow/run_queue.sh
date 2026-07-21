#!/bin/bash
# Auto-queue: sr_only → combined → ont_only → pacbio_only
set -euo pipefail

LOG="$HOME/trio_t2t/nextflow/queue.log"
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

# Step 1: Wait for sr_only to finish (PID 2285692)
log "Waiting for sr_only (PID 2285692) to finish..."
while kill -0 2285692 2>/dev/null; do sleep 60; done
log "sr_only finished"

# Step 2: combined (main T2T: meryl k-mers + Hifiasm trio + Verkko trio)
run_mode combined

# Step 3: pacbio_only (Hifiasm haploid + Verkko HiFi-only)
run_mode pacbio_only

# Step 4: ont_only (Flye + Verkko ONT-only)
run_mode ont_only

log "All pipeline modes complete"
