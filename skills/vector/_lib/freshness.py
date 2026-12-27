"""Возраст справочников.

Считается по дате выпуска, которая записана в самом файле, а не по дню скачивания: свежескачанная копия
с чужого сайта может содержать выпуск многолетней давности.
"""

from __future__ import annotations

import datetime
import re

# Дней от даты выпуска. ClinVar выходит не реже раза в месяц; таблицы PharmCAT закреплены на версии.
MAX_AGE = {"ClinVar": 45, "PharmCAT": 365}


def parse(text) -> datetime.date | None:
    """Дата из «2026-12-21», «20261221», «2026-12-16-15-25» или «21.12.2026»."""
    text = str(text or "")
    if m := re.search(r"(?<!\d)(\d{2})\.(\d{2})\.(\d{4})(?!\d)", text):
        parts = m[3], m[2], m[1]
    elif m := re.search(r"(?<!\d)(\d{4})-?(\d{2})-?(\d{2})(?!\d)", text):
        parts = m.groups()
    else:
        return None
    try:
        return datetime.date(*map(int, parts))
    except ValueError:
        return None


def age(text, today: datetime.date | None = None) -> int | None:
    day = parse(text)
    return None if day is None else ((today or datetime.date.today()) - day).days


def problem(name: str, release, today: datetime.date | None = None) -> str:
    """Почему этот выпуск нельзя считать свежим; пустая строка, если можно."""
    days = age(release, today)
    if days is None:
        return f"{name}: дата выпуска неизвестна"
    if days > MAX_AGE[name]:
        return f"{name}: выпуск {parse(release).isoformat()}, ему {days} дн."
    return ""
