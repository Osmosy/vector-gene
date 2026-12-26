# vector-gene — часть экосистемы Vector

Проект экосистемы Osmosy Vector на базе Hermes Agent.

Личная геномика: структурированные данные пациента в Markdown (OKF) + 40 научных
навыков Google DeepMind (ClinVar, gnomAD, GTEx, AlphaGenome, UniProt и другие),
вендоренных в `skills/science/`, + свои навыки в `skills/vector/`: приём файла чипа или
VCF, сверка с ClinVar без сети, покрытие, фармакогенетика по таблицам PharmCAT, частые
болезни, правила вывода, итоговый отчёт.

## Связанные проекты
- Хаб: https://github.com/Osmosy/vector-work
- Методология: https://github.com/Osmosy/vector-agent-ready
- Источник аналитического слоя: https://github.com/google-deepmind/science-skills (Apache-2.0)

## Для агентов
- Вход — AGENTS.md; разбор файла от начала до врача — WORKFLOW.md; границы навыков — SKILL.md
- Научные скрипты запускаются ТОЛЬКО через `uv run` (см. `skills/science/uv/`)
- Готовый файл чипа или VCF: сначала `genotype_intake`, затем `local_screening` и
  `pharmacogenomics`; выводы — по `interpretation_rules`. «Не прочитано» — не норма
- «Не найдено» писать только с долей проверенного из `coverage_report`
- Готовый отчёт или презентацию сверить: `genome_report/scripts/check_report.py`
- Своё добавлять в `skills/vector/`; `skills/science/` не править, это копия апстрима
- Ключи ищутся в `~/.env` протоколом `skills/science/credentials/` — значение ключа
  не выводить и не читать в контекст
- AlphaGenome: выводы только как молекулярные гипотезы, клинические выводы запрещены
- Запросы к базам уходят наружу: генетические данные — особая категория (GDPR ст. 9,
  152-ФЗ). Прямые идентификаторы не отправляются, но набор редких вариантов может
  указать на человека: по одному варианту на запрос, не весь список в один сервис
- В репозиторий кладётся только синтетика; реальные данные пациента не коммитятся
