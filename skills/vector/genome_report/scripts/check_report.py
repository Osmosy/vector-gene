# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Сверяет готовый текст с файлом генотипов: отчёт, презентацию, страницу. Подходит .md, .txt и .html.

  uv run check_report.py data/patient/reports/REPORT.md --genotypes data/patient/genetic/genotypes.tsv.gz \
      --pgx data/patient/drugs/pgx.json

Находит генотипы, которых нет в файле, «не найдено» про непрочитанные позиции, диплотипы, которых
нельзя было назвать, и слова, обещающие больше, чем файл проверил. Замечает, что выписка из личного
кабинета лежит рядом, а сверки с ней в отчёте нет. Смысл текста скрипт не понимает: чистый результат
не заменяет чтения.
"""

from __future__ import annotations

import argparse
import datetime
import html
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "_lib"))
import freshness  # noqa: E402
import vgkit as vg  # noqa: E402

RSID = re.compile(r"\brs\d{3,}\b")
GENOTYPE = re.compile(r"(?<![\w/>*.])([ACGT])\s?/\s?([ACGT])(?![\w/])")
PAIR = re.compile(r"(\*\d+[A-Z]?(?:\.\d+)?)\s?/\s?(\*\d+[A-Z]?(?:\.\d+)?)")
ABSENT = re.compile(r"не найден|не обнаружен|не выявлен|отсутству|\bнет\b|норма\b", re.I)
UNREAD = re.compile(r"не прочитан|не провер|нет в файле|нет на чипе|нет в vcf|не покрыт|не типирован|не определ|"
                    r"не измерен|не тестир|неизвест|no-call|вывода нет", re.I)
PROMISES = (
    (r"\bриска нет\b|\bриск отсутствует\b|\bнет риска\b", "обещает отсутствие риска: указать, сколько проверено"),
    (r"(?<![\w-])чисто(?![\w-])", "«чисто» без доли проверенного"),
    (r"\bвы здоровы\b|\bты здоров[а]?\b", "вывод о здоровье по генетическому файлу"),
    (r"полностью исключ(?:ен|ён|ает)", "файл болезнь не исключает"),
    (r"токсичности не ожидается", "обещание безопасности лекарства"),
    (r"\bу (?:вас|тебя) (?:болезнь|синдром|диагноз)", "диагноз вместо находки"),
)
GROUPS = {"I": "O", "II": "A", "III": "B", "IV": "AB", "0": "O", "O": "O", "О": "O", "A": "A", "А": "A", "B": "B",
          "В": "B", "AB": "AB", "АВ": "AB"}


def to_lines(text: str, is_html: bool) -> list[tuple[int, str]]:
    """Строки текста с номерами. В HTML убирает код, стили и разметку, не склеивая соседние блоки."""
    if is_html:
        keep = lambda m: "\n" * m[0].count("\n")  # noqa: E731
        text = re.sub(r"(?is)<(script|style|svg)\b.*?</\1>", keep, text)
        text = re.sub(r"(?s)<!--.*?-->", keep, text)
        text = re.sub(r"(?i)</t[dh]>", " | ", text)
        text = re.sub(r"(?i)</(?:p|div|li|h\d|tr|section|ul|ol|table)>|<br\s*/?>", "\v", text)
        text = html.unescape(re.sub(r"<[^>]+>", lambda m: "\n" * m[0].count("\n"), text))
    else:
        text = re.sub(r"[`_]|\*\*", "", text)
    out = []
    for n, line in enumerate(text.split("\n"), 1):
        out += [(n, part.strip()) for part in line.split("\v") if part.strip()]
    return out


def clauses(line: str) -> list[str]:
    """Части предложения: утверждение про один вариант не должно относиться к соседнему."""
    if line.count(" | ") > 1:
        return [line]    # строка таблицы: rsID и генотип стоят в разных ячейках
    return [x for x in re.split(r"[;•]|(?<=[.!?])\s+", line) if x.strip()]


# ---------- проверки ----------

def check_genotypes(line: str, genos: dict) -> list[str]:
    out = []
    for part in clauses(line):
        hits = list(RSID.finditer(part))
        for i, m in enumerate(hits):
            rsid = m[0]
            rest = part[m.end():hits[i + 1].start() if i + 1 < len(hits) else len(part)]
            before = part[hits[i - 1].end() if i else 0:m.start()]
            # Генотип обычно стоит сразу после rsID; если нет, а rsID один, ищем и перед ним.
            said = GENOTYPE.search(rest if part is line else rest[:60]) or (GENOTYPE.search(before) if len(hits) == 1 else None)
            known = genos.get(rsid)
            read = [g for g in known or () if g.state == "ok"]
            if said:
                want = sorted(said.groups())
                if not known:
                    out.append(f"{rsid}: указан генотип {said[0]}, а в файле этой позиции нет")
                elif not read:
                    out.append(f"{rsid}: указан генотип {said[0]}, а позиция не прочитана")
                else:
                    have = [sorted(g.alleles * 2 if len(g.alleles) == 1 else g.alleles) for g in read]
                    if want not in have and sorted(vg.revcomp(a) for a in want) not in have:
                        out.append(f"{rsid}: в тексте {said[0]}, в файле {'/'.join(read[0].alleles)}")
            elif not read and ABSENT.search(part) and not UNREAD.search(part):
                why = "не прочитана" if known else "в файле отсутствует"
                out.append(f"{rsid}: сказано «{ABSENT.search(part)[0]}», но позиция {why}")
    return out


def check_diplotypes(line: str, pgx: dict) -> list[str]:
    out = []
    for m in PAIR.finditer(line):
        before = line[:m.start()]
        genes = [(x.start(), g) for g in pgx for x in re.finditer(rf"\b{g}\b", before)]
        if not genes:
            continue
        at, gene = max(genes)
        if len(before) - at > 60 or PAIR.search(before[at:]) or re.search(r"тест|анализ", before[max(0, at - 30):], re.I):
            continue    # «тест CYP2C9 (*2/*3)» перечисляет аллели, а не называет генотип
        if pgx[gene]["diplotypes"] and "*" not in pgx[gene]["diplotypes"][0]:
            continue
        said = "/".join(sorted(m.groups()))
        allowed = {"/".join(sorted(x.split("/"))) for x in pgx[gene]["diplotypes"] + pgx[gene]["alternatives"]}
        if not allowed:
            out.append(f"{gene}: назван диплотип {m[0]}, а по файлу он не определяется ({pgx[gene]['note'] or 'нет данных'})")
        elif said not in allowed:
            out.append(f"{gene}: назван диплотип {m[0]}, по файлу возможны {', '.join(pgx[gene]['diplotypes'][:4])}")
    return out


def check_frequency(line: str) -> list[str]:
    return ["невыполненная строка «Частота не найдена»"] if re.search(r"Частота не найдена", line) else []


def check_lab(line: str) -> list[str]:
    out = ["сверка с личным кабинетом не сделана"] if "Сверка не сделана:" in line else []
    return out + (["в сверке с личным кабинетом остались неразобранные пункты"] if "Не разобрано вручную:" in line else [])


def missing_lab(path: Path, lines: list[tuple[int, str]]) -> list[tuple[int, str]]:
    """REPORT.md без раздела сверки, хотя выписка из личного кабинета лежит рядом."""
    if path.name != "REPORT.md" or any("Сверка с личным кабинетом" in line for _, line in lines):
        return []
    found = [p.name for p in sorted(path.parent.glob("lab.*"))]
    return [(1, f"рядом лежит {found[0]}, а раздела «Сверка с личным кабинетом» в отчёте нет")] if found else []


MONTHS = ("январ", "феврал", "март", "апрел", "ма", "июн", "июл", "август", "сентябр", "октябр", "ноябр", "декабр")
RELEASE = re.compile(r"ClinVar\b.{0,60}?(?<![\d.])(\d{4}-\d{2}-\d{2}|\d{2}\.\d{2}\.\d{4}|(?:" + "|".join(x if x != "ма" else "ма[йя]" for x in MONTHS)
                     + r")[а-я]*\s+20\d{2})(?!\d)", re.I)


def check_releases(lines: list[tuple[int, str]], today: datetime.date | None = None) -> list[tuple[int, str]]:
    """Числа из разных выпусков ClinVar несравнимы, а старый выпуск не выдают за нынешний."""
    seen: dict[str, tuple[int, datetime.date]] = {}
    for n, line in lines:
        if "для сравнения" in line.lower():
            continue
        for m in RELEASE.finditer(line):
            word, _, year = m[1].partition(" ")
            if day := freshness.parse(m[1]):
                key = day.isoformat()
            else:
                month = next(i for i, x in enumerate(MONTHS, 1) if word.lower().startswith(x))
                day, key = datetime.date(int(year), month, 28), f"{year.strip()}-{month:02d}"
            seen.setdefault(key, (n, day))
    # «декабрь 2026» и «21.12.2026» — один и тот же выпуск.
    seen = {k: v for k, v in seen.items() if len(k) > 7 or not any(x != k and x.startswith(k) for x in seen)}
    if not seen:
        return []
    out = []
    if len(seen) > 1:
        out.append((max(n for n, _ in seen.values()), "числа из разных выпусков ClinVar: " + ", ".join(sorted(seen))
                    + ". Пересчитать по одному или подписать «для сравнения»"))
    newest, (n, day) = max(seen.items(), key=lambda x: x[1][1])
    days = ((today or datetime.date.today()) - day).days
    if days > freshness.MAX_AGE["ClinVar"]:
        out.append((n, f"выпуску ClinVar {newest} уже {days} дн.: обновить справочники и пересчитать"))
    return out


def check_promises(line: str) -> list[str]:
    # В кавычках фразу обычно приводят, чтобы её опровергнуть.
    line = re.sub(r"«[^»]*»|“[^”]*”|\"[^\"]*\"", " ", line)
    return [why for pattern, why in PROMISES if re.search(pattern, line, re.I)]


def abo_from_file(genos: dict) -> set[str] | None:
    """Группа крови по rs8176719: эталон генома сам несёт делецию, то есть аллель O."""
    for g in genos.get("rs8176719", ()):
        if g.state == "ok" and g.ref and len(g.alleles) == 2:
            short = min(len(g.ref), *(len(a) for a in g.alt.split(",")))
            deleted = sum(len(a) == short for a in g.alleles)
            return {2: {"O"}, 1: {"A", "B"}, 0: {"A", "B", "AB"}}[deleted]
    return None


def check_blood(lines: list[tuple[int, str]], genos: dict) -> list[tuple[int, str]]:
    allowed = abo_from_file(genos)
    out = []
    for i, (n, line) in enumerate(lines):
        if not re.search(r"групп\w* крови", line, re.I):
            continue
        tail = re.split(r"групп\w* крови", line, flags=re.I)[1] + " " + (lines[i + 1][1] if i + 1 < len(lines) else "")
        m = re.search(r"(?<![\w*])(IV|III|II|I|AB|АВ|[ABOАВО0])(?![\w*])", tail[:60])
        if not m:
            continue
        if allowed is None:
            out.append((n, f"названа группа крови {m[1]}, а rs8176719 не прочитан: вывести её нельзя"))
        elif GROUPS[m[1]] not in allowed:
            out.append((n, f"названа группа крови {m[1]}, по rs8176719 возможна {' или '.join(sorted(allowed))}"))
    return out


def load_genotypes(path, wanted: set[str]) -> dict:
    out: dict[str, list] = {}
    _, rows = vg.read_table(path)
    for g in rows:
        for ident in g.id.split(";"):
            if ident in wanted:
                out.setdefault(ident, []).append(g)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description="Сверка готового текста с файлом генотипов")
    ap.add_argument("report", nargs="+", help="REPORT.md, презентация .html и другие тексты")
    ap.add_argument("--genotypes", required=True, help="genotypes.tsv.gz из genotype_intake")
    ap.add_argument("--pgx", help="pgx.json из pharmacogenomics")
    a = ap.parse_args()

    texts = {}
    for name in a.report:
        path = Path(name)
        texts[name] = to_lines(path.read_text(encoding="utf-8"), path.suffix.lower() in (".html", ".htm"))
    wanted = {"rs8176719"} | {x for lines in texts.values() for _, line in lines for x in RSID.findall(line)}
    genos = load_genotypes(a.genotypes, wanted)
    pgx = {g["gene"]: g for g in json.loads(Path(a.pgx).read_text(encoding="utf-8"))["genes"]} if a.pgx else {}

    total = 0
    for name, lines in texts.items():
        found = [(n, why) for n, line in lines for why in
                 (*check_genotypes(line, genos), *check_diplotypes(line, pgx), *check_promises(line),
                  *(["осталась метка [ПОЯСНИТЬ]"] if "[ПОЯСНИТЬ" in line else []),
                  *check_frequency(line), *check_lab(line))]
        found += check_releases(lines)
        found = sorted(set(found + check_blood(lines, genos) + missing_lab(Path(name), lines)))
        total += len(found)
        checked = len({x for _, line in lines for x in RSID.findall(line)})
        print(f"{name}: упомянуто rsID {checked}, замечаний {len(found)}")
        for n, why in found:
            print(f"  строка {n}: {why}")
    if not pgx:
        print("  ! Диплотипы не проверялись: нет --pgx")
    return 1 if total else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, OSError) as e:
        sys.exit(f"ошибка: {e}")
