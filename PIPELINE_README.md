# Trio T2T Diploid Assembly Pipeline

Реализация методологии из статьи:
**"A Complete Telomere-to-Telomere Diploid Reference Genome for South Asian Population"**
Sarashetti et al., bioRxiv 2025.07.12.664550

## Данные

| Тип данных | Образец | Файл | Покрытие |
|-----------|---------|------|---------|
| PacBio HiFi | Daughter | `PacBio_Data/Daughter_PB_extracted/Daughter_PB_HiFi.fastq.gz` | ~31.8x |
| ONT | Daughter | `Nanopore_Data/Daughter_ONT_nanopore.fastq.gz` | ~17.5x |
| ONT | Father | `Nanopore_Data/Father_ONT_nanopore.fastq.gz` | ~11.9x |
| ONT | Mother | `Nanopore_Data/Mother_ONT_nanopore.fastq.gz` | ~11.0x |
| Illumina WGS | Daughter | `Illumina_Data/Daughter_Illumina/` | - |
| Illumina WGS | Father | `Illumina_Data/Father_Illumina/` | - |
| Illumina WGS | Mother | `Illumina_Data/Mother_Illumina/` | - |
| BGI/MGI | Daughter | `BGI_Data/Daughter_BGI/Daughter_BGI.bam` | - |
| BGI/MGI | Father | `BGI_Data/Father_BGI/Father_BGI.bam` | - |
| BGI/MGI | Mother | `BGI_Data/Mother_BGI/Mother_BGI.bam` | - |

> **⚠️ Внимание по покрытию:** Статья использовала 103x HiFi + 62x ONT duplex + 216x ultra-long ONT.
> Текущее покрытие (31.8x HiFi, 17.5x ONT) может не дать T2T качества, но достаточно для черновой сборки.

## Структура Pipeline

```
trio_t2t/
├── 00_setup/
│   └── install_tools.sh               # Установка всех инструментов
├── 01_qc/                             # QC reports and scripts
│   ├── 01_quick_qc.sh
│   ├── 02_complete_qc.sh
│   └── reports/
├── 02_assembly/
│   ├── pacbio_only/                   # Сборки из PacBio HiFi (Daughter)
│   │   ├── 01_hifiasm_hifi_only.sh    # Hifiasm: haploid + trio (без ONT)
│   │   └── 02_verkko_hifi_only.sh     # Verkko: haploid + trio (без ONT)
│   ├── ont_only/                      # Сборки из ONT (Daughter/Father/Mother)
│   │   ├── 01_flye_ont.sh             # Flye: nano-hq для всех трёх образцов
│   │   └── 02_verkko_ont.sh           # Verkko: ONT-only (trio для Daughter)
│   ├── sr_only/                       # Сборки из коротких ридов (Illumina + BGI)
│   │   ├── 01_spades.sh               # SPAdes: все три образца (~700 GB RAM)
│   │   └── 02_megahit.sh              # MEGAHIT: все три образца (<100 GB RAM)
│   └── combined/                      # T2T сборка HiFi + ONT (методология статьи)
│       ├── 01_kmer_db.sh              # Meryl k-mer БД из Illumina родителей
│       ├── 02_hifiasm_trio.sh         # Hifiasm v0.19.6 trio-сборка
│       ├── 03_verkko_trio.sh          # Verkko v1.4.1 trio-сборка
│       ├── 04_contig_selection.sh     # Выбор лучших контигов хромосомного масштаба
│       ├── 05_scaffolding.sh          # Скаффолдинг по CHM13 (шаблонный метод)
│       ├── 06_gap_filling.sh          # TGS-GapCloser v1.2.1 + ручное заполнение
│       └── 07_telomere_patching.sh    # SPOA v4.1.4 патчинг теломер
├── 03_polishing/
│   ├── 01_read_binning.sh             # Winnowmap2 биннинг ридов по гаплотипам
│   ├── 02_polishing.sh                # DeepVariant + Sniffles2 + merfin + bcftools
│   └── 03_assembly_qc.sh             # Merqury + CRAQ + Inspector + Flagger
├── 04_annotation/
│   ├── 01_repeat_annotation.sh        # RepeatMasker + Hum-AS-HMMER + CDR
│   └── 02_gene_annotation.sh          # liftOver + liftoff + Bambu RNA-seq
└── 05_analysis/
    ├── 01_sv_calling.sh               # Syri + svim-asm + Jasmine vs CHM13
    ├── 02_methylation.sh              # pb-CpG-tools + modkit + DML/DMR
    └── 03_tech_comparison.sh          # QUAST + Merqury сравнение всех технологий
```

## Данные по технологиям

| Технология | Образец | Инструменты | Скрипты |
|-----------|---------|-------------|---------|
| PacBio HiFi-only | Daughter (31.8x) | Hifiasm, Verkko | `pacbio_only/` |
| ONT-only | Daughter (17.5x), Father (11.9x), Mother (11.0x) | Flye, Verkko | `ont_only/` |
| Short-reads only | Daughter, Father, Mother (Illumina + BGI) | SPAdes, MEGAHIT | `sr_only/` |
| Combined HiFi+ONT | Daughter (31.8x + 17.5x) | Hifiasm+UL, Verkko | `combined/` |

## Запуск (по порядку)

### Вариант A: Только методология статьи (Combined T2T)

```bash
# 0. Установить инструменты
bash trio_t2t/00_setup/install_tools.sh

# 1. Run quality control (FastQC, BAM checks, and read statistics)
bash trio_t2t/01_qc/02_complete_qc.sh
# 2. Сборка Combined (HiFi + ONT)
bash trio_t2t/02_assembly/combined/01_kmer_db.sh       # ~2-4 часа
bash trio_t2t/02_assembly/combined/02_hifiasm_trio.sh  # ~12-24 часа
bash trio_t2t/02_assembly/combined/03_verkko_trio.sh   # ~24-48 часов
bash trio_t2t/02_assembly/combined/04_contig_selection.sh
bash trio_t2t/02_assembly/combined/05_scaffolding.sh
bash trio_t2t/02_assembly/combined/06_gap_filling.sh
bash trio_t2t/02_assembly/combined/07_telomere_patching.sh

# 3. Полировка
bash trio_t2t/03_polishing/01_read_binning.sh
bash trio_t2t/03_polishing/02_polishing.sh
bash trio_t2t/03_polishing/03_assembly_qc.sh

# 4. Аннотация
bash trio_t2t/04_annotation/01_repeat_annotation.sh
bash trio_t2t/04_annotation/02_gene_annotation.sh

# 5. Анализ
bash trio_t2t/05_analysis/01_sv_calling.sh
bash trio_t2t/05_analysis/02_methylation.sh
```

### Вариант B: Все технологии + сравнение

```bash
# PacBio-only (Daughter)
bash trio_t2t/02_assembly/pacbio_only/01_hifiasm_hifi_only.sh
bash trio_t2t/02_assembly/pacbio_only/02_verkko_hifi_only.sh

# ONT-only (Daughter, Father, Mother)
bash trio_t2t/02_assembly/ont_only/01_flye_ont.sh
bash trio_t2t/02_assembly/ont_only/02_verkko_ont.sh

# Short-reads only (все три, выберите один)
bash trio_t2t/02_assembly/sr_only/02_megahit.sh   # <100 GB RAM
# bash trio_t2t/02_assembly/sr_only/01_spades.sh  # ~700 GB RAM

# Combined T2T (все шаги выше)
bash trio_t2t/02_assembly/combined/01_kmer_db.sh
# ... (остальные combined шаги)

# Сравнение всех сборок
bash trio_t2t/05_analysis/03_tech_comparison.sh
```

## Ключевые инструменты (версии из статьи)

| Инструмент | Версия | Назначение |
|-----------|--------|-----------|
| Verkko | v1.4.1 | Trio-сборка (граф-основанная) |
| Hifiasm | v0.19.6-r595 | Trio-сборка (haplotype-resolved) |
| TGS-GapCloser | v1.2.1 | Заполнение гэпов |
| SPOA | v4.1.4 | Консенсус для теломер |
| winnowmap2 | v2.03 | Картирование длинных ридов (repeat-aware) |
| DeepVariant | v1.6.1 | SNV/indel calling |
| Sniffles2 | v2.2 | SV calling из ONT |
| Iris | v1.0.5 | Уточнение SV |
| Jasmine | v1.1.5 | Слияние SV наборов |
| merfin | v1.0 | k-mer фильтрация вариантов |
| bcftools | v1.10.2 | Применение вариантов (consensus) |
| Merqury | v1.3 | QV оценка сборки (k=21, k=31) |
| Flagger | v0.3.3 | Coverage-based оценка ошибок |
| Inspector | v1.3 | SV/SNV ошибки в сборке |
| RepeatMasker | v4.1.5 | Аннотация повторов (Dfam v3.7) |
| liftoff | v1.6.3 | Перенос генных моделей |
| Bambu | v3.10.1 | Транскриптомика длинных ридов |
| Syri | v1.6.3 | Геномное сравнение и SV |
| svim-asm | v1.0.3 | SV из выравнивания сборок |
| modkit | - | ONT метилирование CpG |

## Целевые метрики (из статьи I002C)

| Метрика | Maternal | Paternal |
|---------|----------|---------|
| NG50 | 154.89 Mb | 146.27 Mb |
| Merqury QV (k=21) | 82.05 | 83.08 |
| Error-free (Flagger) | >99% | >99% |
| Duplicated | <0.75% | <0.75% |

## Требуемые внешние файлы

Необходимо получить и поместить в `~/refs/`:
- `chm13v2.0.fa` — CHM13 reference genome
- `GRCh38.fa` — GRCh38 reference
- `gencode.v48.annotation.gtf` — Gencode v48 аннотация
- `rDNA_unit.fa` — rDNA unit reference (~45 kb)

## Примечание по DeepVariant

DeepVariant требует Docker или Singularity:
```bash
singularity pull ~/tools/deepvariant_1.6.1.sif docker://google/deepvariant:1.6.1
singularity pull ~/tools/pepper_deepvariant_r0.8.sif \
    docker://kishwars/pepper_deepvariant:r0.8
```
