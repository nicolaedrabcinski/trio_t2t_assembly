#!/bin/bash
# Safe (re)start of the combined pipeline with -resume. Run from anywhere: ./run_combined.sh
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
SESSION=f4d70afa-5e65-40b5-a9b5-63a7847ff228     # cache of all finished steps (see `nextflow log`)
NF=$HOME/tools/nextflow

# 1. only one Nextflow / Verkko at a time (parallel runs caused OOM before)
if pgrep -f "[n]extflow[.]cli[.]Launcher|[s]nakemake.*verkko" >/dev/null; then
    echo "STOP: Nextflow or Verkko is still running:"; pgrep -fa "[n]extflow[.]cli[.]Launcher|[s]nakemake.*verkko" | cut -c1-120; exit 1
fi

# 2. Verkko runs in a persistent dir (--verkko_dir) so its snakemake resumes instead of restarting.
#    bin/run_verkko.sh (called by the VERKKO process) fails the run if Verkko is not really finished.
VERKKO_DIR=${VERKKO_DIR:-$(ls -d "$PWD"/work/*/*/assembly 2>/dev/null | head -1)}
[ -f "${VERKKO_DIR:-/nonexistent}/verkko.yml" ] || { echo "STOP: no Verkko dir with verkko.yml found (set VERKKO_DIR=...)"; exit 1; }
echo "Verkko dir: $VERKKO_DIR"

# 3. back up the resume cache before touching anything
BK=$HOME/nf_cache_backup_$(date +%Y%m%d_%H%M)
cp -a ".nextflow/cache/$SESSION" "$BK" && echo "cache backed up: $BK"

# 4. Nextflow builds the per-tool envs (envs/*.yml) with conda, so conda must be on PATH
source "$HOME/tools/miniconda3/etc/profile.d/conda.sh"

# 5. run; same session id => finished steps are taken from cache
exec "$NF" run main.nf --mode combined --threads 32 -resume "$SESSION" --verkko_dir "$VERKKO_DIR" -bg
