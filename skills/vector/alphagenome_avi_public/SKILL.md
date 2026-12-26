---
name: alphagenome-avi-public
description: >
  AlphaGenome Variant Impact (AVI) raw_score и PHRED для SNV без API-ключа: читает
  публичный Tabix-архив DeepMind по HTTP Range. Используйте, когда нужен только балл
  варианта (GRCh38), а ключа AlphaGenome нет. Не используйте для инделов, для
  top_modality и feature importance — это навык alphagenome_variant_impact_score.
---

# AlphaGenome AVI без API-ключа

> Research Use Only. Балл — молекулярная гипотеза, не диагноз и не повод менять лечение.

Источник — публичный permissive-архив «AlphaGenome 1 Variant Impact scores and
Phred-scaled scores» (88,5 ГБ Tabix, GRCh38,
<https://deepmind.google.com/science/alphagenome/downloads>). Скрипт читает только нужные
BGZF-блоки и один раз — индекс `.tbi` (3,2 МБ); архив целиком не скачивается.

```bash
# Вариант в кавычках: '>' в shell — перенаправление.
uv run skills/vector/alphagenome_avi_public/scripts/alphagenome_atlas_avi_public.py \
  'chr19:11105588:G>A' --format json
# Список вариантов, по одному в строке:
uv run skills/vector/alphagenome_avi_public/scripts/alphagenome_atlas_avi_public.py \
  --input_file variants.txt --format json -o out.json
```

Пример — LDLR `c.682G>A` (rs121908029) из синтетического шаблона
`data/patient.example/`.

Поля: `raw_score`, `phred` (= `avi_phred`), производный `avi_quantile`
(= 10^(−PHRED/10)). Первый вызов 10–15 с, далее 3–6 с на SNV.

- Только SNV, только GRCh38, только AlphaGenome 1. Координаты hg19 сначала перевести
  навыком `genotype_intake`.
- Нет `top_modality`, вкладов признаков и треков — для них нужен ключ и
  `skills/science/alphagenome_variant_impact_score/scripts/alphagenome_atlas_avi.py`.
- Сервер видит, какие участки архива запрошены. Запрашивать отобранные варианты,
  а не весь список редких вариантов человека.
