# Повторение статьи (Sarashetti et al. 2025) на наших данных — план

Источник: `~/2025.07.12.664550v2.full.pdf`, разделы «A telomere-to-telomere diploid assembly…» и «Genome Assembly and Polishing».
Подробные «Additional methods» в PDF отсутствуют (отдельный файл) — детали шагов 3–7 нужно брать из него.
Состояние на 2026-11-14.

| # | Шаг статьи | Что есть у нас | Статус |
|---|---|---|---|
| 1 | Verkko 1.4.1 trio (HiFi + ONT) | `VERKKO` на Verkko 2.3.2 (в 1.4.1 баг `#!/bin/sh` + pipefail, лечился только ручным патчем пакета) | в работе |
| 2 | Hifiasm trio | `HIFIASM_TRIO` + полировка NextPolish2 | готово |
| 3 | Выбор хромосом из обеих сборок по контигуозности и теломерам | `bin/scaffold_by_template.py` (проверен на hifiasm) | готово, нужен тест с Verkko |
| 4 | Скаффолдинг по CHM13 | то же | готово |
| 5 | 3D-DNA + Omni-C (ручная курация) | Hi-C/Omni-C данных нет | **невозможно** |
| 6 | Удаление ложных гэпов по выравниваниям ридов и пересборок | нет | нужно написать |
| 7 | TGS-GapCloser v1.2.1 | `TGS_GAPCLOSER` (по группам скаффолдов) | готово, не проверено на реальных гэпах |
| 8 | Бининг ридов по гаплотипам | `YAK_TRIOBIN` (yak triobin, HiFi и ONT) | готово, не проверено на реальных данных |
| 9 | Пересборки binned-ридов Hifiasm + LJA | LJA не установлен | нужна установка + модуль |
| 10 | ONT-риды HERRO + Verkko | HERRO нужен GPU, GPU на машине нет | **невозможно** без GPU |
| 11 | Закрытие остальных гэпов по 10 кб флангов (reciprocal best hits) | нет | нужно написать |
| 12 | Патчинг теломер: Tel_Sequences + SPOA по первым/последним 250 кб | `TELOMERE_PATCH` (`bin/patch_telomeres.py`: теломерные риды → концевые окна 250 кб → консенсус SPOA) | готово, проверяется на тесте chr20 |
| 13 | rDNA: локальная пересборка и курация | нет | нужно написать |
| 14 | Полировка T2T-пайплайном: winnowmap2, BWA, DeepVariant, Sniffles2, Iris/Jasmine, merfin, bcftools (2 раунда) | 1 раунд: winnowmap2 (риды своего гаплотипа) → DeepVariant 1.6.1 (docker) → hom-ALT PASS → merfin → bcftools consensus; SV-полировка (Sniffles/Iris) не включена | частично |
| 15 | Оценка: Merqury, Inspector, CRAQ, Flagger, GCI, Juicebox | Merqury, Inspector, CRAQ, Flagger (HMM-Flagger 1.2.1, docker); GCI нет; Juicebox без Hi-C невозможен | почти готово |

## Принципиальные ограничения
- Покрытие: у статьи HiFi 103x + duplex 62x + ultra-long 216x; у нас HiFi 31,8x + ONT 17,5x. Безгэповый T2T получить маловероятно.
- Нет Hi-C → шаг 5 заменяется шаблоном CHM13 (как и сказано в статье для контигов, не попавших в сборку).
- Нет GPU → шаг 10 (HERRO) выпадает; пункты 11 и пересборки будут без корректированных UL-ридов.

## Порядок работ
1. Полный прогон combined с 22.11 с нуля (`nextflow run main.nf -params-file params/combined_daughter.yaml -resume -bg`): все окружения из `envs/*.yml`, Illumina по дорожкам, Verkko 2.3.2 — получить скаффолды + gapcloser.
2. Проверить шаги 3–4 на связке Verkko + hifiasm (реальные данные).
3. Перенести бининг ридов (8) в Nextflow.
4. Установить LJA, добавить пересборки (9).
5. Полировка по статье (14), включая DeepVariant через docker (проверить права на docker).
6. Скрипты: ложные гэпы (6), закрытие гэпов (11), патчинг теломер (12).
7. Оценка (15): добавить CRAQ/Flagger/GCI.
