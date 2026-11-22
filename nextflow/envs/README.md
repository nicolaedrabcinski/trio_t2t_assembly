# Conda environments

Every module declares its own pinned environment:

```groovy
conda "${projectDir}/envs/<tool>.yml"
```

Nextflow builds each env on first use in `conda.cacheDir` (`~/tools/nf-conda-envs/env-<hash>`,
the path is printed in `.nextflow.log`) and keys `-resume` on it.

Rules:
- Never `conda install` / `pip install` into an env Nextflow built. To change a tool version, edit its
  yml: Nextflow builds a new env and `-resume` reruns only the steps that use that tool.
- A new tool gets its own `envs/<tool>.yml` with an exact version, and its module gets the `conda` line.
- No step relies on system-installed tools or on hand-made envs under `~/tools/miniconda3/envs`.
