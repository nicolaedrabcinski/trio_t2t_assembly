# Conda environments

Assembly tools run in one pinned environment per tool (`*.yml` here). Nextflow builds each env
on first use in `conda.cacheDir` (`~/tools/nf-conda-envs/env-<hash>`, printed in .nextflow.log) and keys `-resume` on it.

Rules:
- Never `conda install` / `pip install` into an env Nextflow built. To change a tool, edit its yml:
  Nextflow builds a new env and `-resume` reruns only the steps that use that tool.
- `verkko.yml` (Verkko 1.4.1): after the env is built, run `envs/patch_verkko.sh <env prefix>` once
  (upstream dash/pipefail bug, fixed in later Verkko releases; drop the patch when upgrading).

Not yet migrated (still prebuilt envs under `~/tools/miniconda3/envs`, see `nextflow.config`):
`t2t_qc`, `t2t_polish`, `t2t_eval`, `t2t_sv`, `t2t_annotate`, `t2t_methylation`.
Migrating them invalidates the cached meryl/yak steps (~2 days of compute), so do it before the next
full run (e.g. the replication trio), not mid-run. `t2t_qc.yml` is a snapshot of the current env.
