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

## Структура

```
trio_t2t/
├── nextflow/                  # пайплайн; запускается только через Nextflow
│   ├── main.nf                # --mode qc | sr_only | ont_only | pacbio_only | combined | all
│   ├── workflows/             # workflow на каждый режим + comparison
│   ├── modules/               # процессы: assembly, kmer, polishing, eval, sv, ...
│   ├── bin/                   # скрипты, которые вызывают процессы (scaffold_by_template.py, split_scaffolds.py)
│   ├── envs/                  # окружение на каждый модуль: yml + lock-файл, см. envs/README.md
│   ├── functions/             # чтение таблицы образцов
│   ├── samplesheets/          # таблицы образцов (sample, role, type, path, coverage)
│   ├── params/                # параметры набора данных (-params-file)
│   ├── tests/                 # крошечные тестовые данные для -profile test -stub
│   └── nextflow.config
└── (bash-скриптов шагов больше нет: всё в Nextflow)
```


## Данные по технологиям

| Технология | Образец | Инструменты | Режим |
|-----------|---------|-------------|---------|
| PacBio HiFi-only | Daughter (31.8x) | Hifiasm, Verkko | `--mode pacbio_only` |
| ONT-only | Daughter (17.5x), Father (11.9x), Mother (11.0x) | Flye, Verkko | `--mode ont_only` |
| Short-reads only | Daughter, Father, Mother (Illumina + BGI) | SPAdes, MEGAHIT | `--mode sr_only` |
| Combined HiFi+ONT | Daughter (31.8x + 17.5x) | Hifiasm+UL, Verkko | `--mode combined` |
| Все + сравнение | — | все выше + QUAST/Merqury | `--mode all` |

## Запуск

```bash
cd ~/trio_t2t/nextflow
nextflow run main.nf -params-file params/trio1.yaml --mode combined -resume -bg
```

- Набор данных описывают таблица образцов `samplesheets/<набор>.csv` и файл параметров `params/<набор>.yaml` (оба в git).
  Новое трио — новые два файла, код не меняется. Роли: `child`, `father`, `mother`; типы: `hifi`, `ont`,
  `illumina_r1/r2` (маска по всем дорожкам), `bgi_r1/r2`, `bgi_bam`, `md5`.
- Метилирование CpG считается только из ридов, сохранивших теги модификаций MM/ML: строки `hifi_modbam` / `ont_modbam`
  (невыровненный BAM). В FASTQ этих тегов нет. В trio1 есть только HiFi BAM дочери (5mC от Jasmine на приборе);
  ONT пришли одним FASTQ без тегов, поэтому modkit для trio1 не запускается.
- `-resume` продолжает последнюю сессию: готовые шаги берутся из кэша. Второй запуск в той же папке Nextflow сам не допустит.
- Verkko считает сутками, поэтому его папка snakemake лежит вне `work/`: `verkko_runs/<образец>_<режим>_<подпись>` (параметр `verkko_workdir`). Если задачу остановили (SIGTERM, OOM, перезагрузка), `-resume` продолжает с последнего готового шага snakemake, а не с нуля. Подпись — хэш версии Verkko и реальных путей входов: другой набор входов получает новую папку. Удалять `verkko_runs/` вручную, когда сборка опубликована и больше не нужна.
- TGS-GapCloser тоже считает в постоянной папке `gapcloser_runs/<образец>_<гаплотип>_<подпись>` (параметр `gapcloser_workdir`): шаг 4.1 (minimap2) идёт ~40 ч на гаплотип, и упавшая позже задача продолжает с последнего готового шага. Шаги выполняет `bin/tgs_gapfill.sh` — те же команды и метки шагов, что у обёртки `tgsgapcloser`, плюс одно отличие: на шаг 4.2 идут только риды, выровненные на оба контига по краям хотя бы одного гэпа (все их строки PAF и сами риды в FASTA; заполнитель держит в памяти весь PAF и риды — 16.12.2026 пик 129,5 ГБ, hap1 упал — а гэп заполняет только общими ридами двух краёв) (`--ont_reads_a` заполнителя принимает FASTA, а обёртка передавала туда FASTQ как есть — на test_real с FASTQ не закрылся ни один гэп, с FASTA закрылся 1 из 3 на hap1 и 1 из 4 на hap2). Пик памяти шага 4.2 пишется в `out.fill.time`. Подпись — хэш реальных путей входов и параметров `gapcloser_*`, влияющих на выравнивания. Удалять `gapcloser_runs/` вручную, когда сборка опубликована.
- Ресурсы заданы по измеренным пикам каждого шага; мелкие шаги идут параллельно с крупными, при нехватке памяти шаг перезапускается с большей.
- Результаты публикуются в `results/` жёсткими ссылками (`publish_dir_mode = 'link'`): места не занимают и переживают `nextflow clean`.
  Версии всех инструментов прогона: `results/pipeline_info/software_versions.yml`.
- Итог сборки одной таблицей (T2T-статус по хромосомам, NG50, QV, switch/hamming error, compleasm, теломеры, Inspector, CRAQ, Flagger рядом с целевыми числами статьи): `results/summary/<образец>_assembly_summary.md`.
- Референсы (CHM13, GRCh38, GENCODE v48) закреплены ссылкой и md5 в `nextflow.config`; скачать заново: `nextflow run main.nf --mode refs --outdir ~/refs`. В каждом прогоне md5 настроенных файлов сверяется, при расхождении прогон останавливается. Так же сверяются md5 входных ридов по спискам провайдеров (строки `md5` в таблице образцов).
- На каждый push в GitHub Actions запускаются `nextflow lint` и stub-прогоны всех режимов (`.github/workflows/ci.yml`).
- conda должна быть в PATH: `conda init bash`, а в неинтерактивной ssh-сессии `source ~/tools/miniconda3/etc/profile.d/conda.sh`.
- Следить: `tail -f .nextflow.log`, `nextflow log`; после завершения `results/pipeline_report.html`, `timeline.html`.
- После успешного прогона: `nextflow clean -f -but last`.
- Уведомление о завершении или сбое на почту: `-N <адрес>` к команде запуска. Работает только если на сервере запущен почтовый агент; на сервере проекта служба sendmail сейчас не работает (нужен администратор).

### Проверка на реальных данных (участок 3 Мб)

```bash
# один раз: риды всех образцов с начала chr20 CHM13 (с теломерой p-плеча) + срезы референсов
nextflow run main.nf -params-file params/trio1.yaml --mode test_data --outdir ~/test_data/t2t_chr20p
# весь combined на настоящих программах, ~часы
nextflow run main.nf -profile test_real --mode combined
```

### Проверка за минуты

```bash
nextflow run main.nf -profile test -stub --mode all
```

Прогоняет все режимы на крошечных файлах из `tests/` с заглушками вместо программ: проверяет связки каналов,
имена выходов и таблицу образцов. Запускать после любой правки кода, до настоящего прогона.

## Ключевые инструменты (версии из статьи)

| Инструмент | Версия | Назначение |
|-----------|--------|-----------|
| Verkko | v1.4.1 (у нас 2.3.2) | Trio-сборка (граф-основанная) |
| Hifiasm | v0.19.6-r595 (у нас 0.25.0) | Trio-сборка (haplotype-resolved) |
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
