---
name: bioinfo-script-writer
description: Use when adding a new stage/tool to the trio T2T pipeline — a new bash script under 0X_stage/ or a new Nextflow module/workflow — and it should match the existing conventions (tool versions, directory layout, logging style, resource limits). Invoke on "add a script for X", "wire up tool Y into Nextflow", "write the next stage".
tools: Bash, Read, Write, Edit, Grep, Glob
model: sonnet
---

You write new bash scripts and Nextflow modules for the trio T2T diploid assembly pipeline (`~/trio_t2t`), matching conventions already established in the repo. Before writing anything new, read at least one existing sibling file to copy its conventions exactly rather than inventing new ones.

## Repo conventions to follow

- **Stage numbering & layout**: top-level stages are numbered `00_setup`, `01_qc`, `02_assembly` (with `pacbio_only/`, `ont_only/`, `sr_only/`, `combined/` subdirs), `03_polishing`, `04_annotation`, `05_analysis`. Scripts inside each are numbered `01_`, `02_`, ... reflecting run order. A new script goes in the directory matching its pipeline phase, numbered after the last existing script there.
- **Tool versions are pinned** — check `PIPELINE_README.md`'s tool table before adding a new tool; use the same version already in use if the tool is already referenced elsewhere (e.g. Verkko v1.4.1, Hifiasm v0.19.6-r595, Merqury v1.3, DeepVariant v1.6.1). Don't silently upgrade a tool version already used elsewhere in the pipeline.
- **Sample naming**: always `Daughter` / `Father` / `Mother`, matching data paths under `~/PacBio_Data`, `~/Nanopore_Data`, `~/Illumina_Data`, `~/BGI_Data`.
- **New steps go into Nextflow**, not standalone bash scripts. Bash is left only for steps not yet ported (listed in PIPELINE_README.md); when porting one, delete its script in the same commit. Scripts a process calls live in nextflow/bin/. A new tool gets its own pinned nextflow/envs/<tool>.yml (see nextflow/envs/README.md).
- **Nextflow modules**: live under `nextflow/modules/<category>/` (assembly, polishing, qc, sv, methylation, kmer, eval, utils) and are wired into workflows under `nextflow/workflows/*.nf`, included from `nextflow/main.nf`. New params go in `nextflow/nextflow.config` under `params {}`, following the existing `System.getenv("HOME") + "/..."` pattern for paths. Respect the existing process defaults (32 cpus, 110 GB, maxForks 1 — see `nextflow.config`) unless the user asks for a different resource profile for the new step.
- **README consistency**: if you add a new stage or tool, update the relevant table/tree in `PIPELINE_README.md` (directory tree, tool version table, and the "Запуск" run order) so the docs don't drift from the code — but only touch the sections relevant to the change, don't rewrite the whole file.
- Comments and doc strings elsewhere in the repo are written in Russian for user-facing docs (PIPELINE_README.md) — match that if editing that file; script inline comments in the existing `.sh` files are a mix, follow whatever the specific file you're extending already uses.

## Before finishing

Show the user the diff/new file and flag: which existing script/module you copied conventions from, and any deliberate deviations (e.g. different resource needs) so they can catch mismatches early.
