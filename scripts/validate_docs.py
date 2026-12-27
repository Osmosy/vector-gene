#!/usr/bin/env python3
"""Валидатор документации Vector Gene.

Каждая проверка появилась из реального дефекта, найденного при аудите 18.10.2026:

- в репозитории не было шаблона пациента, хотя README, SKILL.md и .gitignore
  на него ссылались;
- NOTICE.md ссылался на upstream/, а файлы лежали в docs/upstream/ — шесть
  404-х ссылок;
- README утверждал, что у каждого навыка есть scripts/ и references/, хотя у четырёх
  навыков нет scripts/, а у четырёх — references/;
- числа «40 навыков / 66 скриптов / 8357 строк» были проставлены руками и не
  проверялись;
- в SYNTHETIC-примере пациента SUMMARY расходился с таблицами: «активных препаратов 1»
  при двух активных в MEDS, «гипотез 1» при двух, «вопросов 2» при трёх.

Запуск:  python3 scripts/validate_docs.py [--repo-root DIR] [--json]
Выход:   0 — всё чисто; 1 — есть ошибки.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

LINK_RE = re.compile(r"\]\(([^)\s]+)\)")
BADGE_SKILLS_RE = re.compile(r"badge/Skills-(\d+)")
TABLE_ROW_RE = re.compile(r"^\|\s*[^|]+\|\s*(\d+)\s*\|")
PY_COUNT_RE = re.compile(r"(\d+)\s+Python-скрипт")
LINES_RE = re.compile(r"(\d+)\s+строк(?:и)?\s+инструкций")
SKILLS_TEXT_RE = re.compile(r"\b(\d+)\s+(?:[а-яё]+\s+)?навыков")
OWN_SKILLS_RE = re.compile(r"Своих навыков: (\d+)")
VENDOR_MANIFEST = Path("docs") / "upstream" / "science-skills.sha256"


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="ignore")


def skill_dirs(root: Path) -> list[Path]:
    base = root / "skills" / "science"
    if not base.is_dir():
        return []
    return sorted(p for p in base.iterdir() if p.is_dir() and (p / "SKILL.md").is_file())


def py_scripts(root: Path) -> int:
    """Считаем файлы в git, а не на диске: на диске бывают .venv и другой мусор."""
    base = root / "skills" / "science"
    if not base.is_dir():
        return 0
    try:
        out = subprocess.run(
            ["git", "-C", str(root), "ls-files", "skills/science"],
            capture_output=True, text=True, check=True, timeout=30,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return sum(1 for _ in base.rglob("*.py"))
    return sum(1 for line in out.splitlines() if line.endswith(".py"))


def skill_line_count(root: Path) -> int:
    total = 0
    for d in skill_dirs(root):
        total += len(read(d / "SKILL.md").splitlines())
    return total


def check_counts(root: Path) -> list[str]:
    """Число навыков и производные счётчики должны совпадать с текстами."""
    errors: list[str] = []
    dirs = skill_dirs(root)
    actual = len(dirs)
    if actual == 0:
        return ["нет ни одного skills/science/*/SKILL.md"]

    readme = root / "README.md"
    if not readme.is_file():
        return ["нет README.md"]
    readme_text = read(readme)

    badge = BADGE_SKILLS_RE.search(readme_text)
    if not badge:
        errors.append("README: нет бейджа Skills-N")
    elif int(badge.group(1)) != actual:
        errors.append(f"README: бейдж Skills-{badge.group(1)}, а каталогов {actual}")

    for label, path, pattern in (
        ("README", readme, SKILLS_TEXT_RE),
        ("SKILL.md", root / "SKILL.md", SKILLS_TEXT_RE),
        ("agent-description.md", root / "agent-description.md", SKILLS_TEXT_RE),
    ):
        if not path.is_file():
            errors.append(f"{label}: файла нет")
            continue
        found = {int(m.group(1)) for m in pattern.finditer(read(path))}
        if not found:
            errors.append(f"{label}: не найдено упоминание числа навыков")
        elif found != {actual}:
            errors.append(f"{label}: числа {sorted(found)}, а каталогов {actual}")

    # Python-скрипты
    m = PY_COUNT_RE.search(readme_text)
    if not m:
        errors.append("README: нет фразы «N Python-скриптов»")
    else:
        real = py_scripts(root)
        if int(m.group(1)) != real:
            errors.append(f"README: {m.group(1)} Python-скриптов, реально {real}")

    # строки инструкций
    m = LINES_RE.search(readme_text)
    if not m:
        errors.append("README: нет фразы «N строки инструкций»")
    else:
        real = skill_line_count(root)
        if int(m.group(1)) != real:
            errors.append(f"README: {m.group(1)} строк инструкций, реально {real}")

    return errors


def check_group_table(root: Path) -> list[str]:
    """Сумма столбца «Навыков» в таблице групп = общему числу навыков."""
    readme = root / "README.md"
    if not readme.is_file():
        return ["нет README.md"]
    text = read(readme)
    start = text.find("## Навыки")
    end = text.find("## Пайплайн")
    if start == -1 or end == -1 or end <= start:
        return ["README: не найден раздел «Навыки» до «Пайплайн»"]
    total = 0
    rows = 0
    for line in text[start:end].splitlines():
        m = TABLE_ROW_RE.match(line)
        if m:
            total += int(m.group(1))
            rows += 1
    actual = len(skill_dirs(root))
    if rows == 0:
        return ["README: в таблице групп нет строк с числом навыков"]
    if total != actual:
        return [f"README: сумма групп {total}, а каталогов {actual}"]
    return []


def check_own_skills(root: Path) -> list[str]:
    """Свои навыки живут в skills/vector/ и считаются отдельно от вендор-копии."""
    base = root / "skills" / "vector"
    if not base.is_dir():
        return []
    names = sorted(p.name for p in base.iterdir() if (p / "SKILL.md").is_file())
    errors: list[str] = []
    for filename in ("README.md", "SKILL.md"):
        text = read(root / filename)
        found = {int(n) for n in OWN_SKILLS_RE.findall(text)}
        if found != {len(names)}:
            errors.append(f"{filename}: «Своих навыков: {sorted(found) or 'нет'}», а каталогов {len(names)}")
        errors += [f"{filename}: не упомянут skills/vector/{n}" for n in names if n not in text]
    return errors


def check_vendor(root: Path) -> list[str]:
    """skills/science — копия апстрима без правок: иначе обновление молча сотрёт изменения.

    Манифест строится при обновлении копии:
        (cd skills/science && git ls-files -z | sort -z | xargs -0 sha256sum) \\
          > docs/upstream/science-skills.sha256
    """
    manifest = root / VENDOR_MANIFEST
    if not manifest.is_file():
        return [f"нет {VENDOR_MANIFEST}"]
    expected: dict[str, str] = {}
    for line in read(manifest).splitlines():
        digest, _, name = line.partition("  ")
        if name:
            expected[name] = digest
    base = root / "skills" / "science"
    try:
        out = subprocess.run(
            ["git", "-C", str(base), "ls-files", "-z"],
            capture_output=True, text=True, check=True, timeout=30,
        ).stdout
        actual = set(filter(None, out.split("\0")))
    except (OSError, subprocess.SubprocessError):
        actual = set(expected)
    errors = [f"skills/science/{n}: файла нет в апстриме, место своим навыкам — skills/vector/"
              for n in sorted(actual - set(expected))]
    for name, digest in sorted(expected.items()):
        path = base / name
        if not path.is_file():
            errors.append(f"skills/science/{name}: файл апстрима отсутствует")
        elif hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            errors.append(f"skills/science/{name}: изменён относительно апстрима")
    return errors


def check_links(root: Path) -> list[str]:
    """Все относительные ссылки в наших *.md должны вести на существующие файлы."""
    errors: list[str] = []
    targets = list(root.glob("*.md")) + list((root / "docs").glob("*.md"))
    data_dir = root / "data"
    if data_dir.is_dir():
        targets += list(data_dir.rglob("*.md"))
    targets += list((root / "skills" / "vector").rglob("*.md"))
    # skills/science — вендор: его ссылки не наша ответственность.
    for path in sorted(set(targets)):
        base = path.parent
        for m in LINK_RE.finditer(read(path)):
            href = m.group(1).strip()
            if href.startswith(("http://", "https://", "mailto:", "#", "data:")):
                continue
            href = href.split("#", 1)[0].split("?", 1)[0]
            if not href:
                continue
            target = (base / unquote(href)).resolve()
            if not target.exists():
                errors.append(f"{path.relative_to(root)}: битая ссылка {href}")
    return errors


SOURCES = Path("docs") / "SOURCES.md"
HOST_RE = re.compile(r"https?://([A-Za-z0-9.-]+\.[a-z]{2,})")
NOT_SOURCES = {"schemas.openxmlformats.org"}


def check_sources(root: Path) -> list[str]:
    """Каждый сайт, на который опираются свои навыки, должен быть описан в docs/SOURCES.md."""
    base = root / "skills" / "vector"
    if not base.is_dir():
        return []
    path = root / SOURCES
    if not path.is_file():
        return [f"нет {SOURCES}: источники данных нигде не описаны"]
    bare = lambda h: h.lower().removeprefix("www.")  # noqa: E731
    known = {bare(h) for h in HOST_RE.findall(read(path))}
    used: dict[str, Path] = {}
    for f in sorted(base.rglob("*")):
        if f.suffix in (".md", ".py", ".tsv", ".sh"):
            for h in HOST_RE.findall(read(f)):
                used.setdefault(bare(h), f.relative_to(root))
    return [f"{f}: источника {h} нет в {SOURCES}" for h, f in used.items() if h not in known | NOT_SOURCES]


def check_gitkeep(root: Path) -> list[str]:
    """Файлы, обещанные .gitignore как !.../.gitkeep, должны существовать."""
    errors: list[str] = []
    gi = root / ".gitignore"
    if not gi.is_file():
        return ["нет .gitignore"]
    for line in read(gi).splitlines():
        line = line.strip()
        if not line.startswith("!") or not line[1:].endswith(".gitkeep"):
            continue
        rel = line[1:]
        if not (root / rel).exists():
            errors.append(f".gitignore обещает {rel}, файла нет")
    return errors


def check_duplicates(root: Path) -> list[str]:
    """Дубли строк в .gitignore (например, __pycache__/ дважды)."""
    gi = root / ".gitignore"
    if not gi.is_file():
        return [".gitignore нет"]
    entries = [ln.strip() for ln in read(gi).splitlines() if ln.strip()]
    seen: set[str] = set()
    dups: set[str] = set()
    for entry in entries:
        if entry in seen:
            dups.add(entry)
        seen.add(entry)
    return [f".gitignore: дубль {d}" for d in sorted(dups)]


GENETIC_SUFFIXES = (".vcf", ".vcf.gz", ".gvcf.gz", ".bcf", ".bam", ".cram", ".fastq.gz", ".fq.gz",
                    "genotypes.tsv.gz", "screening_checked.tsv")


def check_private_data(root: Path) -> list[str]:
    """В git не должно быть рабочего каталога пациента и генетических файлов.

    .gitignore защищает только от случайного `git add`: файл, добавленный с -f или
    до появления правила, он не остановит. Здесь смотрим, что реально отслеживается.
    """
    try:
        out = subprocess.run(
            ["git", "-C", str(root), "ls-files", "-z"],
            capture_output=True, text=True, check=True, timeout=30,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    errors: list[str] = []
    for name in filter(None, out.split("\0")):
        if name.startswith("data/patient/"):
            errors.append(f"{name}: рабочие данные пациента в git (шаблон — data/patient.example/)")
        elif name.lower().endswith(GENETIC_SUFFIXES):
            errors.append(f"{name}: генетический файл в git")
        elif name.rsplit("/", 1)[-1] in ("REPORT.md", "doctor.html", "lab_check.md", "lab_check.json", "lab_review.tsv"):
            errors.append(f"{name}: отчёт с генотипами в git, его место — data/patient/reports/")
    return errors


def check_patient_summary(root: Path) -> list[str]:
    """Числа в SUMMARY.md должны совпадать с таблицами в том же каталоге.

    Метки обязательны: если SUMMARY существует, а счётчика нет — это ошибка, а не повод
    пропустить проверку. Гипотезы считаются только со статусом «открыта».
    """
    base = root / "data" / "patient.example"
    summary = base / "SUMMARY.md"
    if not summary.is_file():
        return []
    text = read(summary)
    errors: list[str] = []

    def active_meds(path: Path) -> int:
        return sum(1 for line in read(path).splitlines()
                   if line.startswith("|") and "| активен |" in line)

    def open_hypotheses(path: Path) -> int:
        total = 0
        for line in read(path).splitlines():
            if not line.startswith("|"):
                continue
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            if len(cells) >= 4 and cells[0].isdigit() and cells[3].lower().startswith("открыта"):
                total += 1
        return total

    def questions(path: Path) -> int:
        return sum(1 for line in read(path).splitlines() if line.startswith("- "))

    cases = (
        ("Активных препаратов", "MEDS.md", active_meds),
        ("Открытых гипотез", "HYPOTHESES.md", open_hypotheses),
        ("Вопросов врачу", "QUESTIONS.md", questions),
    )
    for label, filename, counter in cases:
        m = re.search(rf"{label}:\s*(\d+)", text)
        path = base / filename
        if not m:
            errors.append(f"SUMMARY: нет строки «{label}: N»")
            continue
        if not path.is_file():
            errors.append(f"SUMMARY: счётчик «{label}» есть, а {filename} нет")
            continue
        real = counter(path)
        if int(m.group(1)) != real:
            errors.append(f"SUMMARY: «{label}: {m.group(1)}», а в {filename} — {real}")
    return errors


def main() -> int:
    parser = argparse.ArgumentParser(description="Валидатор документации Vector Gene")
    parser.add_argument("--repo-root", default=None, help="корень репозитория")
    parser.add_argument("--json", action="store_true", help="вывод в JSON")
    args = parser.parse_args()

    root = Path(args.repo_root).resolve() if args.repo_root else Path(__file__).resolve().parent.parent
    checks = {
        "counts": check_counts(root),
        "group_table": check_group_table(root),
        "own_skills": check_own_skills(root),
        "vendor": check_vendor(root),
        "links": check_links(root),
        "sources": check_sources(root),
        "gitkeep": check_gitkeep(root),
        "gitignore_dups": check_duplicates(root),
        "patient_summary": check_patient_summary(root),
        "private_data": check_private_data(root),
    }
    errors = [f"[{name}] {msg}" for name, msgs in checks.items() for msg in msgs]

    if args.json:
        print(json.dumps({"root": str(root), "errors": errors, "ok": not errors},
                         ensure_ascii=False, indent=2))
    else:
        if errors:
            print(f"Ошибок: {len(errors)}")
            for e in errors:
                print(f"  - {e}")
        else:
            own = len(list((root / "skills" / "vector").glob("*/SKILL.md")))
            print(f"OK: документация согласована ({len(skill_dirs(root))} навыков апстрима, своих {own})")
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
