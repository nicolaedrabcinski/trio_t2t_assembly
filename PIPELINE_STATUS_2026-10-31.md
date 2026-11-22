# Trio T2T pipeline status

**Checked:** 2026-10-31 02:45 UTC  
**Overall:** input QC is complete, but the combined Nextflow run is stopped and there is no finished, polished, assembly-QC-validated T2T genome yet.

The combined workflow's `-preview` graph check completed successfully without executing tasks. This confirms the workflow parses and constructs its process graph; it does not validate runtime behavior or complete the assembly.

## Completed

- **Input read QC**
  - FastQC reports exist for all 10 Illumina FASTQ files.
  - All 10 FastQC reports have **no FAIL modules**. They do have warnings: per-sequence GC content across the files, per-tile sequence quality in two Daughter files, and overrepresented sequences in Mother R2. Review those modules in the individual FastQC HTML reports; warnings are not by themselves proof of bad data.
  - SeqKit/NanoPlot statistics are present for ONT reads from all three samples.
  - HiFi statistics are present for Daughter and Father.
  - BGI BAMs for all three samples passed `samtools quickcheck`; `samtools stats` and `flagstat` reports were generated.
  - A Daughter HiFi k=21 Meryl database and histogram were generated for QC.
- **Existing assemblies and intermediate results**
  - MEGAHIT short-read assemblies exist for Daughter, Father, and Mother.
  - Hifiasm trio produced two phased Daughter primary-contig GFA files (hap1 and hap2).
  - Verkko has logs and an intermediate `hifi-corrected.fasta.gz`; the final expected Verkko assembly FASTA was not found.
  - HiFi alignment BAMs exist for both Daughter haplotypes. These are alignment inputs/intermediates, not polished final FASTAs.

## QC measurements

| Data | Sample | Result |
|---|---|---:|
| PacBio HiFi | Daughter | 31.8×; read N50 19,385 bp |
| PacBio HiFi | Father | 33.9×; read N50 18,956 bp |
| ONT | Daughter | 17.5×; read N50 16,991 bp; 1,011 reads >100 kb |
| ONT | Father | 11.9×; read N50 20,717 bp; 1,284 reads >100 kb |
| ONT | Mother | 11.0×; read N50 24,367 bp; 1,047 reads >100 kb |
| BGI/MGI BAM | Daughter | approximately 35.6× from aligned bases |
| BGI/MGI BAM | Father | approximately 33.5× from aligned bases |
| BGI/MGI BAM | Mother | approximately 33.5× from aligned bases |

Coverage estimates use a 3-Gb genome denominator, so they are approximate. Illumina provider reports are present, and FastQC ran on the raw files; the Illumina yield figures are not re-derived in this summary.

## Not complete

- **Combined Nextflow workflow:** stopped on 2026-10-30 at 19:30 UTC after receiving `SIGTERM`. The active `COMBINED_ASSEMBLY:MERYL_COUNT_HPC (Father)` task has exit code **143**; the other 9 tasks were still pending. No Nextflow process is currently running.
- **Remaining combined stages:** the interrupted parent k-mer task must be resumed; trio yak databases, remaining GFA conversion and assembly/polishing tasks, gap closing, and final statistics/QC have not completed in this run.
- **Final assembly validation:** no completed polished haplotype FASTAs or final Merqury/Inspector assembly-QC reports were found. Do not describe the current output as a finished T2T assembly.
- **Annotation and downstream analysis:** no result directories/artifacts were found for repeat/gene annotation, structural-variant analysis, methylation analysis, or technology comparison.
- **Optional input availability:** no Hi-C or RNA-seq files were found in the project data directories. Confirm whether they exist elsewhere if those analyses are required.

## Risks and follow-up

1. Resume the combined workflow with `-resume` and monitor the task status and logs; the previous stop was a signal, not a reported Meryl data error.
2. Keep disk space under close watch: the last observed free space was about 439 GB (95% filesystem use), while Meryl and assembly outputs can be large.
3. Review the FastQC warning modules, especially Mother R2 overrepresented sequences and the two Daughter per-tile warnings.
4. Treat the current assemblies as drafts until polishing and assembly-level QC complete. The available Daughter HiFi (31.8×) and ONT (17.5×) coverage are below the cited paper's input coverage, so T2T completeness should not be assumed.

## Evidence

- Input QC summary: `01_qc/reports/SUMMARY.txt`
- FastQC reports: `01_qc/reports/illumina/`
- BGI BAM statistics: `01_qc/reports/bgi/`
- Actual combined-run log: `nextflow/.nextflow.log` (last run entry is 2026-10-30 19:30 UTC)
- Successful no-execution preview log: project-root `.nextflow.log` (2026-10-31 02:48 UTC)
- Interrupted Meryl task: `nextflow/work/02/58c3efc95c93cababedd9f8bbde637/`
- Existing combined assembly outputs: `nextflow/results/assembly/combined/Daughter/`
