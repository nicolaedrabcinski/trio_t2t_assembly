# Conda environments

Each module runs in its own locked environment:

```groovy
conda "${projectDir}/envs/<tool>.lock.txt"
```

- `<tool>.yml` — the spec you edit: the tool and its exact version.
- `<tool>.lock.txt` — generated from the spec by `envs/lock.py`: every package (dependencies included) as an
  exact URL + md5 for linux-64. Nextflow builds the env from it (`~/tools/nf-conda-envs/env-<hash>`), so every
  run gets bit-identical software, and `-resume` is keyed on it.

Changing a tool:

```bash
# edit envs/<tool>.yml, then (conda on PATH)
python3 envs/lock.py <tool>
git add envs/<tool>.yml envs/<tool>.lock.txt
```

Rules:
- Never `conda install` / `pip install` into an env Nextflow built; change the yml and re-lock.
- A new tool gets its own yml + lock file, and its module gets the `conda` line.
- Python helpers in `bin/` are uv scripts (`#!/usr/bin/env -S uv run --script`, inline metadata with
  `exclude-newer`); they run in the `uv` env (python + uv). `UV_PYTHON_DOWNLOADS=never` keeps uv on that python.
- Bioinformatics tools (hifiasm, meryl, Verkko, ...) are not Python packages, so uv cannot provide them; they
  come from bioconda/conda-forge through the lock files.
