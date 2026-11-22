#!/bin/bash
# Run Verkko so that Nextflow sees the TRUE outcome.
#
# Why: Verkko 1.4.1's launcher ignores the exit code of its inner snakemake (the last statement
# for non-HiC runs is an `if ... fi`, i.e. exit 0), so a failed assembly looked like a success.
# Success is therefore decided here from the snakemake log + the expected output files.
#
# usage: run_verkko.sh <persistent_workdir> <outdir_for_nextflow> -- <verkko arguments without -d>
#   persistent_workdir : lives OUTSIDE the Nextflow task dir, so snakemake's own resume works
#                        across Nextflow retries / re-launches and nothing is recomputed.
#   outdir_for_nextflow: gets symlinks to the final FASTAs + verkko_summary.tsv
set -uo pipefail

WORKDIR=$(readlink -m "$1"); OUT=$2; shift 2
[ "${1:-}" = "--" ] && shift
REQUIRED=(assembly.fasta assembly.haplotype1.fasta assembly.haplotype2.fasta)
HEARTBEAT_S=${VERKKO_HEARTBEAT_S:-600}

fail() { echo "[run_verkko] FAILED: $*" >&2; write_summary FAILED "$*"; exit 1; }

write_summary() {   # state, message
    mkdir -p "$OUT"
    {
        printf "key\tvalue\n"
        printf "state\t%s\n" "$1"
        printf "message\t%s\n" "$2"
        printf "workdir\t%s\n" "$WORKDIR"
        printf "snakemake_log\t%s\n" "${LOG:-NA}"
        printf "steps\t%s\n" "$(grep -E 'steps \([0-9]+%\) done' "${LOG:-/dev/null}" 2>/dev/null | tail -1 | tr -s ' ' || true)"
        for f in "${REQUIRED[@]}"; do
            printf "%s_bytes\t%s\n" "$f" "$(stat -L -c %s "$WORKDIR/$f" 2>/dev/null || echo 0)"
        done
    } > "$OUT/verkko_summary.tsv"
}

# 1. the known dash/pipefail bug must be patched (see envs/patch_verkko.sh)
SM=$(dirname "$(readlink -f "$(command -v verkko)")")/../lib/verkko/Snakefiles/3-alignTips.sm
if awk 'prev == "#!/bin/sh" && /pipefail/ { bad = 1 } { prev = $0 } END { exit !bad }' "$SM" 2>/dev/null; then
    fail "Verkko 3-alignTips.sm still uses #!/bin/sh with pipefail; run envs/patch_verkko.sh"
fi

mkdir -p "$WORKDIR" "$OUT"

# 2. heartbeat: periodically copy the snakemake progress line into the Nextflow task log
heartbeat() {
    while sleep "$HEARTBEAT_S"; do
        l=$(ls -t "$WORKDIR"/.snakemake/log/*.snakemake.log 2>/dev/null | head -1)
        [ -n "$l" ] && echo "[run_verkko $(date +%H:%M)] $(grep -E 'steps \([0-9]+%\) done' "$l" | tail -1 | tr -s ' ') | running: $(grep -E '^(rule|checkpoint) ' "$l" | tail -1)"
    done
}
heartbeat & HB=$!; disown $HB
stop_hb() { pkill -P "$HB" 2>/dev/null; kill "$HB" 2>/dev/null; }   # also kill its sleep, which would hold stdout open
trap stop_hb EXIT

# 3. run (re-invoking in an existing workdir resumes; finished steps are skipped)
echo "[run_verkko] verkko -d $WORKDIR $*"
verkko -d "$WORKDIR" "$@" 2>&1 | tee "$OUT/verkko.log"
echo "[run_verkko] verkko launcher exit code (NOT trusted): ${PIPESTATUS[0]}"
stop_hb

# 4. decide the true outcome
LOG=$(ls -t "$WORKDIR"/.snakemake/log/*.snakemake.log 2>/dev/null | head -1 || true)
[ -n "${LOG:-}" ] || fail "no snakemake log found in $WORKDIR/.snakemake/log"

if grep -q -E '^Error in rule|Exiting because a job execution failed|LockException|MissingOutputException' "$LOG"; then
    echo "[run_verkko] errors in $LOG:" >&2
    grep -n -A6 -E '^Error in rule|LockException|MissingOutputException' "$LOG" | head -40 >&2
    grep -q LockException "$LOG" && echo "[run_verkko] hint: stale lock -> run 'snakemake --unlock' in $WORKDIR" >&2
    fail "snakemake reported errors (see above)"
fi
grep -q -E 'steps \(100%\) done|Nothing to be done' "$LOG" || fail "snakemake did not finish all steps: $(grep -E 'steps \([0-9]+%\) done' "$LOG" | tail -1)"

for f in "${REQUIRED[@]}"; do
    [ -s "$WORKDIR/$f" ] || fail "expected output missing or empty: $WORKDIR/$f"
    ln -sf "$WORKDIR/$f" "$OUT/$f"
done

write_summary OK "all steps done, outputs present"
echo "[run_verkko] OK"
