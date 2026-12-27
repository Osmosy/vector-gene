<div align="center">

<img src="assets/vector-logo.png" alt="Vector Gene" width="200"/>

# Vector Gene

[![Architecture: live](https://img.shields.io/badge/Architecture-live_diagram-4f8ff7.svg)](https://osmosy.github.io/vector-gene/docs/vector-gene.architecture.html)

**Личная геномика с AI-агентами: шаблон данных пациента + 40 научных навыков Google DeepMind**

[![Hermes Agent](https://img.shields.io/badge/Hermes-Agent-blue.svg)](https://github.com/NousResearch/hermes-agent)
[![Ecosystem: Vector](https://img.shields.io/badge/Ecosystem-Vector-blue.svg)](https://osmosy.github.io/)
[![Skills: 40](https://img.shields.io/badge/Skills-40-orange.svg)](skills/science)
[![Databases: 30+](https://img.shields.io/badge/Databases-30%2B-green.svg)](#навыки)
[![Source: Google DeepMind](https://img.shields.io/badge/Source-Google%20DeepMind-blueviolet.svg)](https://github.com/google-deepmind/science-skills)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache%202.0-yellow.svg)](LICENSE)

**Документация:** [Порядок работы](WORKFLOW.md) · [Для агентов](AGENTS.md) · [Навыки](#навыки) · [Архитектура (live)](https://osmosy.github.io/vector-gene/docs/vector-gene.architecture.html) · [Ограничения](#ограничения)

</div>

---

Личная геномика силами одного человека и AI-агента. Структурированные данные в Markdown
+ 40 доменных навыков, которые ходят в реальные научные базы и модели, + агент как слой
рассуждений. Файлы пациента хранятся локально; наружу уходят только запросы к базам
(варианты, rsID, последовательности) — без прямых идентификаторов: имени, документов,
файла целиком.

Второй слой — коллекция [Science Skills](https://github.com/google-deepmind/science-skills)
от Google DeepMind (Apache-2.0), вендорится в `skills/science/`: 40 навыков, 66 Python-скриптов,
8357 строк инструкций. Аналитика берётся оттуда, а не изобретается заново.

## Архитектура

```
Данные пациента (OKF, локально)
  data/patient/*.md, genetic/raw/, drugs/responses.md
        │
        ▼
Hermes Agent — слой рассуждений
        │
        ├── ГЕНОМИКА   clinvar · gnomad · dbsnp · gtex · encode · ucsc · unibind · jaspar · ensembl
        ├── МОДЕЛИ     alphagenome ×3 (AVI-скоры, анализ варианта, deep-links в Atlas)
        ├── БЕЛКИ      alphafold · pdb · foldseek · uniprot · interpro · string · hpa · msa · similarity · pymol
        ├── ХИМИЯ      chembl · pubchem · openfda · opentargets · clinical_trials
        ├── ЛИТЕРАТУРА pubmed · europepmc · openalex · arxiv · biorxiv
        ├── ПУТИ/ОНТОЛОГИИ reactome · quickgo · embl_ebi_ols
        ├── ПОСЛЕДОВАТЕЛЬНОСТИ ncbi_sequence_fetch
        ├── ПРОЧЕЕ     predictingthepast
        ├── СЛУЖЕБНЫЕ  uv · credentials · workflow_skill_creator
        └── СВОИ       приём файла · сверка с ClinVar без сети · покрытие · фармакогенетика · частые болезни · отчёт · сверка с лабораторией
        │
        ▼
Гипотезы для врача (никогда — диагнозы)
```

Полная живая диаграмма: [docs/vector-gene.architecture.html](docs/vector-gene.architecture.html)

## Навыки

40 навыков в `skills/science/`, сгруппированы по домену. Каждый — каталог с `SKILL.md`;
у большинства есть `scripts/` и `references/` (не у всех: например, `credentials` и `uv` —
только инструкции); зависимости объявляются на уровне навыка.

| Группа | Навыков | Что закрывает |
|--------|---------|---------------|
| Геномика и варианты | 12 | AlphaGenome ×3, ClinVar, dbSNP, gnomAD, Ensembl, GTEx, ENCODE, UCSC, UniBind, JASPAR |
| Белки и структуры | 10 | AlphaFold DB, PDB, Foldseek, UniProt, InterPro, STRING, HPA, MSA, поиск гомологов, PyMOL |
| Химия, лекарства, клиника | 5 | ChEMBL, PubChem, openFDA, Open Targets, ClinicalTrials.gov |
| Литература | 5 | PubMed, Europe PMC, OpenAlex, arXiv, bioRxiv/medRxiv |
| Пути и онтологии | 3 | Reactome, QuickGO, EMBL-EBI OLS |
| Последовательности | 1 | NCBI sequence fetch |
| Гуманитарные науки | 1 | PredictingThePast (Aeneas, Ithaca — древние тексты) |
| Инфраструктура | 3 | uv, credentials, workflow_skill_creator |

### Свои навыки

Вендор-копия в `skills/science/` не правится: её целостность сверяется с
`docs/upstream/science-skills.sha256`. Всё, что добавляет сам Vector Gene, лежит в
`skills/vector/`. Своих навыков: 9.

| Навык | Что делает |
|-------|------------|
| `genotype_intake` | приём файла чипа или VCF: сборка, доля прочитанного, пол, координаты мтДНК, перевод в GRCh38 |
| `local_screening` | сверка всего файла с ClinVar без сети, с отметкой, что файл не проверяет |
| `interpretation_rules` | правила вывода: наследование, звёзды, расхождения лабораторий, подтверждение находок чипа |
| `pharmacogenomics` | диплотипы и препараты по таблицам PharmCAT, кроме CYP2D6 и HLA |
| `coverage_report` | что файл проверил: 84 гена ACMG SF v3.3 и варианты, частые в России, — «эталон», «не прочитано», «нет на чипе» |
| `common_disease_risk` | маркеры каталога GWAS, полигенные оценки PGS Catalog, локальная импутация чипа |
| `genome_report` | `REPORT.md` для человека, `doctor.html` для врача, сверка готового текста с файлом |
| `lab_report_check` | сверка отчёта лаборатории или личного кабинета с файлом: что совпало, что противоречит файлу, рекомендациям или самому отчёту |
| `alphagenome_avi_public` | балл AVI для SNV без API-ключа, из публичного Tabix-архива |

## Пайплайн

Инструменты пайплайна (`fastqc`, `bwa`, `samtools`, `bcftools`) — внешние: в коллекции
навыков их нет, ставятся отдельно (conda/bioconda). Перед первым запуском нужны индексы
референса: `bwa index ref/hg38.fa` и `samtools faidx ref/hg38.fa`.

```
FASTQ → fastqc → bwa mem (hg38, -R read group) → samtools collate → fixmate -m
      → samtools sort → samtools markdup → samtools index → bcftools mpileup/call
      → dbSNP / ClinVar / gnomAD / AlphaGenome / GTEx / ENCODE
```

Для WGS рекомендуемый путь — GATK/DeepVariant; выше минимальный пример для панели/WES.
Для готовых файлов чипа (23andMe, Genotek, AncestryDNA) первые шаги не нужны:

```
файл чипа или VCF → genotype_intake → local_screening     → находки по одной: ClinVar, gnomAD
                                    → coverage_report     → что проверено, а что нет
                                    → pharmacogenomics    → показать врачу
                                    → common_disease_risk → по желанию
                                    → lab_report_check    → обязательно, если есть выписка из кабинета
                                    → genome_report       → отчёт и страница для врача
```

Весь путь от файла до врача — в [WORKFLOW.md](WORKFLOW.md); он написан для любого агента и
предлагает два варианта: **1 — просто расшифровка** без вопросов и **2 — с вопросами** (один
опросник, «нет данных» — полный ответ). Короткий список команд — в
[SKILL.md](SKILL.md#готовый-файл-чипа-или-vcf). Сквозные цепочки, которые коллекция держит намеренно:

- `dbSNP → ClinVar → gnomAD → AlphaGenome → GTEx → ENCODE` — некодирующий вариант
- `UniProt → InterPro → AlphaFold → Foldseek → STRING → PyMOL` — незнакомый белок
- `Open Targets → ChEMBL → ClinicalTrials → openFDA → PubMed` — терапевтическая мишень

## Источники

Данные берутся только самые свежие. Где искать, как часто обновляется каждый источник и чему верить, —
в [docs/SOURCES.md](docs/SOURCES.md). Проверить справочники на диске, ничего не скачивая:

```bash
uv run skills/vector/local_screening/scripts/fetch_refs.py --check
```

## Правило интерпретации

Высокий квантиль без проверки магнитуды — ловушка. Квантиль 0.99 при сыром балле 0.01
означает «значимого молекулярного эффекта не предсказано», а не находку. Три из шести
готовых кейсов в `alphagenome_single_variant_analysis` — отрицательные результаты и
границы модели. Подробнее — в [SKILL.md](SKILL.md#правило-интерпретации-из-alphagenome_single_variant_analysis).

## Быстрый старт

```bash
git clone https://github.com/Osmosy/vector-gene.git && cd vector-gene
```

1. **uv.** Научные скрипты запускаются через `uv run`; системный Python не подходит.
   Установка: `curl -LsSf https://astral.sh/uv/install.sh | sh` (детали — `skills/science/uv/`).

2. **Навыки.** Вендор-копия уже в репозитории — `skills/science/`, ставить ничего не нужно.
   Альтернатива для другого агента: `npx skills add google-deepmind/science-skills/`.

3. **Ключи** — только для части навыков. Открыть `~/.env` редактором (не `echo`, иначе
   значение попадёт в историю shell), добавить нужные строки, затем `chmod 600 ~/.env`:

   ```bash
   ALPHAGENOME_API_KEY=...   # нужен для API/фич; AVI SNV можно без ключа (публичный Tabix)
   OPENALEX_API_KEY=...      # обязателен для literature_search_openalex
   USER_EMAIL=...            # обязателен для protein_sequence_msa (EBI); NCBI тоже читает
   NCBI_API_KEY=...          # опционально: 10 req/s вместо 3
   NCBI_EMAIL=...            # опционально: идентификация клиента для NCBI
   NCBI_TOOL=...             # опционально: идентификация клиента для NCBI
   FDA_API_KEY=...           # опционально: выше лимит openFDA
   ```

ClinVar, dbSNP, PubMed, openFDA, NCBI работают без ключа, но с лимитами частоты.

**AlphaGenome без ключа.** Для SNV AVI (`raw_score` + `PHRED`, GRCh38) есть публичный
permissive-архив «AlphaGenome 1 Variant Impact scores and Phred-scaled scores»
(88,5 ГБ Tabix, <https://deepmind.google.com/science/alphagenome/downloads>).
Навык `skills/vector/alphagenome_avi_public/` читает только нужные BGZF-блоки по HTTP
Range (плюс `.tbi` 3,2 МБ): `uv run … 'chr19:11105588:G>A' --format json`. Без `top_modality`/feature importance —
для них нужен API-ключ. Первый вызов ~10–15 с, далее 3–6 с/SNV.
Проверка ключа идёт протоколом `skills/science/credentials/` — значение в контекст
модели не попадает.

## Проверка

```bash
python3 scripts/validate_docs.py              # документация, вендор-копия, защита данных
python3 -m unittest discover -s tests         # свои навыки на синтетических данных
```

Тесты `test_pgx_pharmcat.py` сверяют выбор диплотипов с тестами самого PharmCAT и
пропускаются, если его копии нет: `fetch_refs.py pharmcat`.

## Ограничения

- **Чип проверяет малую часть известных патогенных вариантов**, а его редкие находки часто
  ложные. Отчёты показывают долю проверенного; любую находку подтверждает клинический тест.
- **AlphaGenome — Research Use Only.** Клиническое применение запрещено условиями
  доступа к API; выводы только как гипотезы.
- **WGS требует ресурсов** (~100 ГБ FASTQ и выравнивание на hg38) — на ноутбуке
  реалистично считать 23andMe/VCF, а не полный геном.
- **AlphaMissense без публичного API** — только веса модели или precomputed-база.
  Отдельного скора нет, но вклад AlphaMissense виден внутри AVI (`top_modality`,
  `fi_ALPHAMISSENSE` при `--include_features`): это модальность AVI, а не standalone-скор.
- **Навыки — обёртки над внешними API**: недоступность базы ломает навык.
- **У источников данных свои лицензии** (GTEx, HPA, Reactome, Open Targets, UniProt,
  RCSB, UCSC, NCBI) — с требованием атрибуции. См. [docs/upstream/](docs/upstream/).

## Приватность

- **Файлы пациента остаются на машине.** Рабочая копия `data/patient/` закрыта в
  `.gitignore` целиком; в git лежит только шаблон `data/patient.example/` с синтетикой.
- **Весь файл сверяется локально.** Свои навыки не отправляют генотипы в сеть: справочники
  скачиваются заранее, одинаковые для всех, импутация тоже идёт на машине.
- **Отчёты содержат настоящие генотипы.** Их место — `data/patient/reports/`, а не `docs/`:
  оттуда публикуется сайт.
- **Наружу уходят запросы к базам.** Навыки обращаются к ClinVar/NCBI, gnomAD, GTEx,
  ENCODE, UCSC, Ensembl, UniProt, PDB, AlphaFold DB, ChEMBL, PubChem, openFDA,
  Open Targets, ClinicalTrials.gov, PubMed/Europe PMC/OpenAlex/arXiv/bioRxiv,
  Reactome, QuickGO, OLS, Foldseek/BLAST. В запросе — rsID, координаты варианта или
  последовательность; прямые идентификаторы (имя, документы, файл целиком) не отправляются.
- **Но это всё равно персональные данные.** Генетические данные — особая категория
  (GDPR ст. 9, 152-ФЗ), а набор редких вариантов может указать на человека. Поэтому:
  запрашивать по одному варианту, не отправлять полный список редких вариантов в один
  сервис, учитывать, что сервис ведёт логи запросов.
- **AlphaGenome — отдельный случай.** Вариант (последовательность и координаты)
  уходит в Google по API-ключу; ключ хранится в `~/.env` (права 600) и в контекст
  модели не попадает — проверка через `skills/science/credentials/`.
- Выводы агента — гипотезы для врача, не назначения.

## Источник

Аналитический слой — [google-deepmind/science-skills](https://github.com/google-deepmind/science-skills)
(Apache-2.0), вендорится в `skills/science/` с сохранением лицензии и файла условий
`SKILL_LICENSES.md`. Шаблон данных пациентов основан на
[Rai220/my-health-public](https://github.com/Rai220/my-health-public).

> Не является официальным продуктом Google: навыки вендорятся без изменений,
> апстрим прямо указывает «not an official Google product».

> Выводы агента — гипотезы для обсуждения с врачом, не медицинские назначения.
> Реальные данные пациента никогда не загружаются в репозиторий.
