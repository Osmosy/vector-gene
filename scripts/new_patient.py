#!/usr/bin/env python3
"""Завести пустой рабочий каталог пациента: data/patient/.

Структура и заголовки таблиц берутся из data/patient.example/, вымышленные данные — нет:
иначе агент может принять строку шаблона за факт о человеке. Существующий каталог не
трогается. Только стандартная библиотека.

    python3 scripts/new_patient.py [--variant 1|2]
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Чего в шаблоне нет, а порядку работы (WORKFLOW.md) нужно.
FAMILY = """
## Семья

| Родственник | Болезнь | Возраст начала | Генетический тест |
|-------------|---------|----------------|-------------------|
"""

STEPS = ("Подготовка", "Приём файла", "Опрос", "Согласие", "Находки и покрытие", "Лекарства",
         "Углубление", "Частые болезни", "Отчёт", "Врач")

CONSENTS = ("Модели можно читать результаты (облачная модель передаёт их своему сервису)",
            "Показать результаты по генам из списка SENSITIVE",
            "Скачать большие справочники (гигабайты)")


def journal(variant: str = "1") -> str:
    rows = []
    for n, name in enumerate(STEPS, 1):
        if variant == "1" and n in (3, 7):
            rows.append(f"| {n} | {name} | пропущен | | | вариант 1 |")
        else:
            rows.append(f"| {n} | {name} | не начат | | | |")
    asks = "\n".join(f"| {text} | не спрошено | |" for text in CONSENTS)
    label = "1 — просто расшифровка" if variant == "1" else "2 — с вопросами"
    return (f"# TODO\n\nВариант: {label}\n\n## Ход работы\n\nШаги описаны в `WORKFLOW.md`. Статусы: не начат, в работе, "
            f"сделан, пропущен, остановлен.\n\n"
            f"| Шаг | Название | Статус | Дата | Кто | Результат или причина |\n"
            f"|-----|----------|--------|------|-----|-----------------------|\n" + "\n".join(rows) + f"\n\n"
            f"## Согласия\n\n| Вопрос | Ответ | Дата |\n|--------|-------|------|\n{asks}\n\n"
            f"## Следующие дела\n")


def blank(text: str) -> str:
    """Заголовок файла и первая таблица без строк."""
    title = re.sub(r"\s*—\s*SYNTHETIC\s*$", "", text.splitlines()[0])
    lines = text.splitlines()
    for i, line in enumerate(lines[:-1]):
        if line.startswith("|") and re.fullmatch(r"\|[\s:|-]+\|", lines[i + 1]):
            return f"{title}\n\n{line}\n{lines[i + 1]}\n"
    return f"{title}\n"


def create(example: Path, target: Path, variant: str = "1") -> list[Path]:
    if target.exists():
        raise SystemExit(f"ошибка: {target} уже есть, ничего не изменено")
    made = []
    for src in sorted(example.rglob("*")):
        dst = target / src.relative_to(example)
        if src.is_dir():
            dst.mkdir(parents=True, exist_ok=True)
        elif src.suffix == ".md":
            dst.parent.mkdir(parents=True, exist_ok=True)
            text = journal(variant) if src.name == "TODO.md" else blank(src.read_text(encoding="utf-8"))
            if src.name == "HISTORY.md":
                text += FAMILY
            dst.write_text(text, encoding="utf-8")
            made.append(dst)
    return made


def main() -> int:
    ap = argparse.ArgumentParser(description="Пустой рабочий каталог пациента без данных шаблона")
    ap.add_argument("--target", type=Path, default=ROOT / "data" / "patient")
    ap.add_argument("--variant", choices=("1", "2"), default="1", help="вариант разбора: 1 — без вопросов, 2 — с вопросами")
    a = ap.parse_args()
    target = a.target
    made = create(ROOT / "data" / "patient.example", target, a.variant)
    print(f"создан {target}: файлов {len(made)}. Файл с генотипами положить в {target / 'genetic' / 'raw'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
