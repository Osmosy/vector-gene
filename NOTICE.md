# Лицензии и источники

## Код и документация этого репозитория

Copyright 2026 Osmosy.

Apache-2.0 — см. [LICENSE](LICENSE). Шаблон данных пациентов основан на
[Rai220/my-health-public](https://github.com/Rai220/my-health-public) (без лицензии
в апстриме — структура каталогов воспроизведена как идея, текст написан заново).

Копирайт Google на файлы в `skills/science/` остаётся у Google LLC (см. ниже).

## Навыки в `skills/science/`

Вендорная копия [google-deepmind/science-skills](https://github.com/google-deepmind/science-skills),
Apache-2.0. Оригинальные файлы апстрима сохранены без изменений:

| Файл | Что это |
|------|---------|
| [science-skills-LICENSE.txt](docs/upstream/science-skills-LICENSE.txt) | Apache License 2.0 (Copyright 2026 Google LLC) |
| [science-skills-SKILL_LICENSES.md](docs/upstream/science-skills-SKILL_LICENSES.md) | условия использования сторонних баз (таблица «навык → URL») |
| [science-skills-README.md](docs/upstream/science-skills-README.md) | README апстрима, включая дисклеймер «not an official Google product» |
| [science-skills-plugin.json](docs/upstream/science-skills-plugin.json) | манифест плагина апстрима (v1.3.0) |
| [science-skills-CONTRIBUTING.md](docs/upstream/science-skills-CONTRIBUTING.md) | правила контрибуции апстрима |

Копия зафиксирована на 2026-10-18: коммит апстрима `99f3085bcb40514cdba7833205b3dedbf473b26d`
(manifest 1.3.0, дата коммита 2026-10-15). Тега `v1.3.0` в апстриме нет — последний тег `v1.2.4`,
поэтому фиксируется хеш, а не имя версии.

### Что покрывает Apache-2.0, а что нет

- **Скрипты и инструкции навыков** — Apache-2.0, можно свободно использовать,
  изменять и распространять с сохранением копирайта Google и текста лицензии.
- **Данные, полученные через навыки** — под условиями своих источников. Таблица
  источников: [docs/upstream/science-skills-SKILL_LICENSES.md](docs/upstream/science-skills-SKILL_LICENSES.md).
  У части баз условия с требованием атрибуции: GTEx, Human Protein Atlas, Reactome,
  Open Targets, UniProt/InterPro/QuickGO (Terms of Use EMBL-EBI), RCSB PDB, UCSC,
  NCBI (ClinVar, dbSNP, PubMed, sequence fetch).

### Отдельные ограничения

- **AlphaGenome (DeepMind)** — Research Use Only. Доступ к выводам требует API-ключа,
  условия которого запрещают клиническое применение. Навык обязывает агента не давать
  медицинских советов и не переводить высокий балл в диагноз. Публичной страницы с
  текстом условий нет — они принимаются при регистрации ключа.
- **Личные генетические данные** — ограничения задаются соглашением лаборатории, а не
  лицензией навыков. Работа локальным агентом; загрузка в облачную LLM может
  противоречить такому соглашению.
- **PyMOL** — сам навык только управляет установленным PyMOL; лицензия PyMOL отдельная
  (Schrödinger), см. ссылку в SKILL_LICENSES.

## Источники данных своих навыков (`skills/vector/`)

В репозитории лежат эталон мтДНК и короткие списки: гены ACMG SF, варианты из опубликованных
работ, перечни болезней и оценок. Остальное скачивается на машину пользователя, в
`~/.cache/vector-gene`.

| Источник | Где используется | Условия |
|----------|------------------|---------|
| rCRS, NC_012920.1 (NCBI) | `genotype_intake/references/` | общедоступная последовательность GenBank/RefSeq |
| Chain-файл GRCh37→GRCh38 (Ensembl) | `genotype_intake` | без ограничений, [условия Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html) |
| ClinVar (NCBI) | `local_screening` | общедоступные данные, просят ссылаться на источник |
| GenCC | `interpretation_rules` | CC0 1.0, [thegencc.org](https://thegencc.org/) |
| gnomAD v2 (набор GATK) | `local_screening`, по желанию | без ограничений, просят ссылаться на источник |
| PharmCAT v3.5.1 | `pharmacogenomics` | код MPL-2.0; данные ClinPGx — CC BY-SA 4.0 |
| ACMG SF v3.3 (Genet Med 2025;27:101454) | `coverage_report/references/` | список генов; описания написаны заново |
| RUSeq, ЭССЕ-Вологда и две другие работы | `coverage_report/references/` | перечень вариантов со ссылками; координаты из ClinVar |
| Каталог GWAS (NHGRI-EBI) | `common_disease_risk` | [условия EMBL-EBI](https://www.ebi.ac.uk/about/terms-of-use/), ссылаться на исходную работу |
| PGS Catalog | `common_disease_risk` | условия EMBL-EBI и авторов каждой оценки, ссылаться на работу |
| 1000 Genomes, 30x | `common_disease_risk` | открытые данные, просят ссылаться на источник |
| Опубликованные работы о маркерах и тестах | `lab_report_check/references/` | ссылки на статьи; тексты не копировались |
| Beagle 5.5 | `common_disease_risk`, по желанию | GNU GPL, скачивается отдельно и в репозиторий не входит |

Правила выбора диплотипа написаны заново по описанию PharmCAT, код не копировался. Отчёт
`pgx.md` содержит данные ClinPGx: при публикации указать источник и сохранить лицензию
CC BY-SA 4.0.
