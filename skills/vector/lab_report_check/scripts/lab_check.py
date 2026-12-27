# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Сверяет отчёт лаборатории (личный кабинет, выписка) с результатами других навыков.

  uv run lab_check.py отчёт.docx --genetic data/patient/genetic --drugs data/patient/drugs \\
    --out-dir data/patient/reports

По каждому пункту отчёта: подтверждается, противоречит, файл этого не показывает, проверить нечем.
Отдельно — где отчёт противоречит сам себе. Пункт, который скрипт не узнал, не считается безопасным:
его разбирает агент и записывает итог в lab_review.tsv. Повторный запуск вносит эти итоги в результат.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve()
SKILLS = HERE.parents[2]
for sub in ("_lib", "interpretation_rules/scripts", "genome_report/scripts"):
    sys.path.insert(0, str(SKILLS / sub))
import check_report as check  # noqa: E402
import report  # noqa: E402
import rules  # noqa: E402
import vgkit as vg  # noqa: E402

REFS = HERE.parents[1] / "references"
STATUS = {
    "differs": "Противоречит файлу или рекомендациям",
    "confirmed": "Подтверждается",
    "weak": "Слабая подсказка",
    "not_supported": "Не подтверждается",
    "unseen": "Файл этого не показывает",
    "no_method": "Проверить по файлу нечем",
    "consent": "Не сверяется без согласия",
    "unknown": "Не распознано, проверить вручную",
}
# Итоги, которые агент пишет в lab_review.tsv.
VERDICTS = {"противоречие": "differs", "совпало": "confirmed", "слабая подсказка": "weak",
            "не подтверждается": "not_supported", "проверить нечем": "no_method"}
REVIEW = "lab_review.tsv"
REVIEW_HEAD = ("n", "claim", "verdict", "why", "source")
SMALL_PERCENT = 5        # «высокий риск 3 %» — повод показать, что отчёт спорит сам с собой
READ = ("variant", "reference", "reference_alt_differs", "other_allele")
STRONG = ("matches", "check", "carrier")
TIER = {
    "matches": "патогенный вариант, генотип подходит под тип наследования", "check": "патогенный вариант, вывод требует уточнения",
    "carrier": "носительство", "low_penetrance": "низкая пенетрантность", "conflicting": "лаборатории расходятся в оценке",
    "weak": "оценка без критериев", "common": "частый маркер, есть у многих здоровых людей",
}
SECTIONS = (
    ("sport", r"спорт|фитнес|sports?"),
    ("ability", r"способност(?:и|ей)|талант(?:ы|ов)?|характера?|личност(?:ь|и)|интеллекта?|abilities|personality"),
    ("origin", r"происхождени[ея]|гаплогрупп[аы]?|ancestry|haplogroups?"),
    ("drug", r"лекарств[ао]?|препарат(?:ы|ов)|фармакогенетика|medications?|drugs?"),
    ("other", r"заболевани[яй]|болезн(?:и|ей)|здоровье|носительство|питани[ея]|nutrition|health"),
)
GOOD = re.compile(r"низк\w*\s+риск|риск\w*\s+(?:низк|обычн|средн|не повышен)|средн\w*\s+риск|обычн\w*\s+риск|норм[аеы]\b|"
                  r"нормальн|не (?:обнаруж|выявл|найден|повышен|является носител)|отсутств|стандартн\w* (?:доз|эффект)")
PERCENT = re.compile(r"\d+(?:[.,]\d+)?\s?%")
ENDINGS = "а|у|ом|е|ы|ов|ам|ами|ах|я|ю|ем|и|ей|й|ь|ью|ой"      # опечатка «клопидогрелл» остаётся нераспознанной
BULLET = re.compile(r"^(?:[-–—•*·]|\d+[.)])\s+")
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


# ---------- чтение отчёта ----------

def docx_lines(path: Path) -> list[str]:
    """Абзацы документа Word; строка таблицы — одна строка с « | » между ячейками."""
    try:
        with zipfile.ZipFile(path) as z:
            body = ET.fromstring(z.read("word/document.xml")).find(f"{W}body")
    except (zipfile.BadZipFile, KeyError, ET.ParseError) as e:
        raise vg.InputError(f"{path}: не удалось прочитать как .docx ({e})") from None

    def text(node) -> str:
        out = []
        for x in node.iter():
            if x.tag == f"{W}t":
                out.append(x.text or "")
            elif x.tag in (f"{W}tab", f"{W}br"):
                out.append(" ")
        return "".join(out)

    def walk(node):
        for x in node:
            if x.tag == f"{W}p":
                yield text(x)
            elif x.tag == f"{W}tr":
                yield " | ".join(t for t in (" ".join(text(p) for p in c.iter(f"{W}p")).strip() for c in x.iter(f"{W}tc")) if t)
            else:
                yield from walk(x)

    return list(walk(body)) if body is not None else []


def read_lines(path: Path) -> list[str]:
    kind = path.suffix.lower()
    if kind == ".docx":
        return docx_lines(path)
    if kind == ".pdf":
        if not shutil.which("pdftotext"):
            raise vg.InputError("для PDF нужна программа pdftotext (пакет poppler-utils); без неё сохраните текст в .txt")
        done = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, text=True)
        if done.returncode or not done.stdout.strip():
            raise vg.InputError(f"{path}: текста в PDF нет, похоже на скан. Перепишите пункты в .txt")
        return done.stdout.splitlines()
    if kind in (".txt", ".md", ".csv", ".tsv", ".html", ".htm"):
        raw = path.read_text(encoding="utf-8-sig", errors="replace")
        raw = re.sub(r"\[([^\]\n]+)\]\{[^}\n]*\}", r"\1", raw)      # разметка pandoc: [Питание]{.underline}
        return [line for _, line in check.to_lines(raw, kind in (".html", ".htm"))]
    raise vg.InputError(f"{path}: формат {kind or 'без расширения'} не читается; подойдут .docx, .pdf, .html, .txt")


def norm(text: str) -> str:
    return re.sub(r"\s+", " ", text.lower().replace("ё", "е")).strip()


def section_of(line: str) -> str | None:
    """Раздел, если строка — заголовок: ключевое слово есть, а самого пункта («раздел — пункт») нет."""
    low = norm(line).rstrip(".: ")
    if len(low) > 90 or re.search(r"\s[-–—]\s|:|\||rs\d{3,}", low):
        return None
    head = re.split(r"[.!]\s", low)[0]
    return next((name for name, pat in SECTIONS if re.fullmatch(rf"(?:\S+\s+){{0,2}}(?:{pat})(?:\s+и\s+\S+)?", head)), None)


def split_items(lines: list[str]) -> tuple[list[dict], list[str]]:
    """Пункты с их разделом и строки, принятые за заголовки. Ничего не выбрасывается молча."""
    items, heads, section = [], [], "other"
    for raw in lines:
        line = BULLET.sub("", re.sub(r"\s+", " ", raw).strip(" \t|"))
        if len(re.sub(r"[^A-Za-zА-Яа-яЁё]", "", line)) < 3:
            continue
        found = section_of(line)
        # «Конькобежный спорт» внутри раздела «Спорт» — пункт, а не новый раздел.
        if found and (found != section or found == "other"):
            section = found
            heads.append(line)
        else:
            items.append({"n": len(items) + 1, "text": line, "section": section, "head": len(heads) - 1})
    return items, heads


# ---------- справочники ----------

def rows(name: str, directory: Path = REFS) -> list[dict]:
    with open(directory / name, encoding="utf-8") as fh:
        return list(csv.DictReader((x for x in fh if x[:1] != "#"), delimiter="\t"))


def drug_patterns(names: list[str]) -> list[tuple[re.Pattern, str]]:
    """Название по-английски или по-русски; у русского допускается падежное окончание."""
    out = []
    for en in names:
        out.append((re.compile(rf"(?<!\w){re.escape(en.lower())}(?!\w)"), en))
        ru = norm(report.DRUGS.get(en, ""))
        if ru:
            stem = ru.split(" альфа")[0]        # «альфа-2b» пишут по-разному, препараты зависят от одного гена
            stem = stem[:-1] if stem[-1] in "аяьй" else stem
            out.append((re.compile(rf"(?<!\w){re.escape(stem)}(?:{ENDINGS})?(?!\w)"), en))
    return out


# ---------- сверка ----------

class Checker:
    def __init__(self, data: report.Data, checked: list[dict], genotypes: dict, markers: list[dict]):
        self.d = data
        self.genotypes = genotypes
        self.markers = markers
        self.diseases = rows("diseases_ru.tsv")
        self.topics = rows("no_method.tsv")
        self.notes = rows("drug_notes.tsv")
        self.traits = rows("traits_ru.tsv")
        self.trait_names = {r["trait_id"]: r["name"] for r in rows("traits.tsv", SKILLS / "common_disease_risk/references")}
        self.known: dict[str, list[int]] = {}
        for r in checked:
            for gene in r["gene"].split(","):
                k = self.known.setdefault(gene, [0, 0])
                k[0] += r["status"] in READ
                k[1] += 1
        self.pgx = {g["gene"]: g for g in (data.pgx or {}).get("genes", ())}
        self.drug_genes = (data.pgx or {}).get("drug_genes")
        self.drugs = drug_patterns(sorted(self.drug_genes or ()))
        self.said_genes: set[str] = set()
        self.said_drugs: set[str] = set()

    def item(self, text: str, section: str) -> dict:
        low = norm(text)
        good = bool(GOOD.search(low))
        for step in (self.by_rsid, self.by_drug, self.by_drug_note, self.by_gene, self.by_marker, self.by_trait, self.by_topic):
            result = step(text, low, section, good)
            if result:
                break
        else:
            result = self.unrecognised(section)
        return {"text": text, "section": section, **result}

    def unrecognised(self, section: str) -> dict:
        if section == "drug" and self.drug_genes:
            return out("unknown", f"Среди {len(self.drug_genes)} препаратов с рекомендациями CPIC и DPWG такого названия нет. Или "
                                  "рекомендаций не существует, или название записано иначе. О безопасности препарата это не говорит")
        if section == "drug":
            return out("unknown", "Фармакогенетика не посчитана: сначала запустить `pgx.py call`")
        return out("unknown", "Навык не знает этой темы. Это не значит, что пункт верен или неверен")

    def by_rsid(self, text, low, section, good):
        """Лаборатория назвала rsID: сравнить генотип с файлом напрямую."""
        ids = list(dict.fromkeys(check.RSID.findall(text)))
        if not ids:
            return None
        parts, states = [], []
        for rsid in ids:
            read = [g for g in self.genotypes.get(rsid, ()) if g.state == "ok"]
            if not read:
                parts.append(f"{rsid}: {'не прочитано' if rsid in self.genotypes else 'нет на чипе'}")
                states.append("unseen")
                continue
            have = "/".join(read[0].alleles)
            wrong = check.check_genotypes(text, {rsid: read})
            stated = check.GENOTYPE.search(text)
            if stated and any(w.startswith(rsid) for w in wrong):
                parts.append(f"{rsid}: в файле {have}, лаборатория указала другой генотип")
                states.append("differs")
            else:
                parts.append(f"{rsid}: в файле {have}" + (", совпадает" if stated else ""))
                states.append("confirmed" if stated else "unseen")
        status = next(s for s in ("differs", "unseen", "confirmed") if s in states)
        tail = ". Генотип — это ещё не вывод о болезни" if status == "confirmed" else ""
        return out(status, "; ".join(parts) + tail)

    def by_drug(self, text, low, section, good):
        named = list(dict.fromkeys(en for pat, en in self.drugs if pat.search(low)))
        if not named:
            return None
        self.said_drugs.update(named)
        lines, states = [], []
        for genes in dict.fromkeys(tuple(self.drug_genes[n]) for n in named):
            if any(not self.d.visible(g) for g in genes):
                return self.no_consent()
            drugs = [n for n in named if tuple(self.drug_genes[n]) == genes]
            found = [self.drug_gene(g, drugs) for g in genes]
            states += [state for state, _ in found]
            # Препарат называется явно: в пункте «А и Б» навык мог узнать только один из двух.
            lines.append(", ".join(report.DRUGS.get(n, n) for n in drugs) + " — " + "; ".join(why for _, why in found))
        if "found" in states:
            status = "differs" if good else "confirmed"
        elif "unseen" in states:
            status = "unseen"
        elif "open" in states:
            status = "unknown"
        else:
            status = "confirmed" if good else "differs"
        return out(status, ". ".join(lines) + ". Показать врачу до назначения, самостоятельно ничего не менять")

    def by_drug_note(self, text, low, section, good):
        """Лаборатория пугает препаратом, который при этом генотипе как раз предлагают взамен."""
        r = next((r for r in self.notes if re.search(r["pattern"], low)), None)
        g = self.pgx.get(r["gene"]) if r else None
        if g is None:
            return None
        if not self.d.visible(r["gene"]):
            return self.no_consent()
        if not good and any(x["drug"] == r["instead_of"] for x in g["drugs"]):
            return out("differs", f"{r['gene']}: {report.phenotype(g)}; {r['note']}. Отметка лаборатории — не противопоказание. "
                                  "Показать врачу обе записи, самостоятельно ничего не менять", r["source"])
        return out("no_method", f"Рекомендаций менять {r['name']} по генотипу в навыке нет. О безопасности препарата это не говорит. "
                                "Надёжнее: решение врача", r["source"])

    def drug_gene(self, gene: str, drugs: list[str]) -> tuple[str, str]:
        """Что известно о гене, от которого зависит препарат."""
        g = self.pgx.get(gene)
        if g is None:
            return "unseen", f"{gene}: по этому файлу не определяется"
        if any(x["drug"] in drugs for x in g["drugs"]):
            self.said_genes.add(gene)
            return "found", f"{gene}: {report.phenotype(g)}, рекомендации меняют назначение"
        if not g["diplotypes"] or g["provisional"] or g["tier1_missing"]:
            return "unseen", f"{gene}: важные позиции не прочитаны, вывода нет"
        if not g["phenotypes"]:
            return "open", (f"{gene}: в файле {report.diplotype(g)}, готового вывода в таблицах PharmCAT нет, "
                            "открыть рекомендацию на clinpgx.org")
        return "usual", f"{gene}: {report.phenotype(g)}, рекомендации при таком результате назначение не меняют"

    def no_consent(self) -> dict:
        return out("consent", "Пункт касается генов, о которых сначала спрашивают. Эта фраза одинакова при любом результате")

    def by_gene(self, text, low, section, good):
        if section in ("sport", "ability", "origin"):
            return None
        symbols = {w for w in re.findall(r"(?<![\w-])[A-Z][A-Z0-9]{1,8}(?![\w-])", text) if w in self.known or w in rules.SENSITIVE}
        row = next((r for r in self.diseases if re.search(r["pattern"], low)), None)
        genes = sorted(symbols) or (row["genes"].split(",") if row else [])
        if not genes:
            return None
        if any(not self.d.visible(g) for g in genes):
            return self.no_consent()
        self.said_genes.update(genes)
        hits = [h for h in self.d.screening["findings"] if h["gene"] in genes]
        blind = f". Чип не видит: {row['blind']}" if row and row["blind"] else ""
        if hits:
            strong = [h for h in hits if h["tier"] in STRONG]
            shown = strong or hits
            text = "; ".join(f"{h['gene']} {h['rsid'] or 'ClinVar ' + h['id']}, {h['genotype']} ({h['zygosity']}): "
                             f"{TIER[h['tier']]}, звёзд ClinVar {h['stars']} из 4" for h in shown[:3])
            text += f" и ещё {len(shown) - 3}" if len(shown) > 3 else ""
            text += ". Подтвердить клиническим тестом" if strong else ". Среди патогенных находок навык его не числит"
            return out("differs" if good and strong or not good and not strong else "confirmed", text + blind)
        read, total = (sum(self.known.get(g, (0, 0))[i] for g in genes) for i in (0, 1))
        what = (f"{', '.join(genes)}: прочитано {read} из {total} известных патогенных вариантов, среди них находок нет"
                if total else f"{', '.join(genes)}: в сверке с ClinVar этих генов нет")
        return out("unseen", what + ". Файл не подтверждает и не исключает" + blind)

    def by_marker(self, text, low, section, good):
        m = next((m for m in self.markers if re.search(m["pattern"], low)), None)
        if not m:
            return None
        where = f"{m['gene']} {m['rsid']}"
        read = [g for g in self.genotypes.get(m["rsid"], ()) if g.state == "ok"]
        if not read:
            return out("unseen", f"{where}: позиция не прочитана или её нет на чипе", m["source"])
        have = sorted(read[0].alleles)
        shown = "/".join(read[0].alleles)
        if not set(have) <= {m["ref"], m["alt"]}:
            return out("unseen", f"{where}: в файле {shown}, это не ожидаемые аллели {m['ref']} и {m['alt']}", m["source"])
        fits = have == sorted(m["genotype"].split("/"))
        return out("confirmed" if fits != good else "differs", f"{where}, в файле {shown}: {m['effect'] if fits else m['otherwise']}. "
                   "Один маркер объясняет малую часть различий между людьми", m["source"])

    def by_trait(self, text, low, section, good):
        if section in ("sport", "ability", "origin", "drug"):
            return None
        row = next((r for r in self.traits if re.search(r["pattern"], low)), None)
        if not row:
            return None
        name = self.trait_names[row["trait_id"]]
        name = name[0].upper() + name[1:]
        parts = []
        g = next((t for t in (self.d.gwas or {}).get("traits", ()) if t["trait_id"] == row["trait_id"]), None)
        if g and g.get("max_with_raf"):
            parts.append(f"аллелей риска {g['copies_with_raf']}, в среднем у людей {g['expected']:.0f}".replace(".", ","))
        score = next((s for s in (self.d.pgs or {}).get("scores", ()) if s["trait_id"] == row["trait_id"]), None)
        if score and score["shown"]:
            low_end, high_end = score["interval"]
            parts.append(f"место {score['percentile']:.0f} из 100, диапазон {low_end:.0f}–{high_end:.0f}. Это не вероятность заболеть")
            if low_end <= 50 <= high_end:
                return out("unseen", f"{name}: " + "; ".join(parts) + ". Диапазон слишком широк для вывода")
            return out("confirmed" if (low_end > 50) != good else "differs", f"{name}: " + "; ".join(parts))
        if score:
            parts.append(f"полигенная оценка не посчитана: прочитано {score['read']} из {score['variants']} вариантов, нужна импутация")
        elif not self.d.gwas:
            parts.append("навык common_disease_risk не запускали")
        else:
            parts.append("полигенной оценки в навыке нет")
        return out("unseen", f"{name}: " + "; ".join(parts))

    def by_topic(self, text, low, section, good):
        r = next((r for r in self.topics if r["section"] == section or r["pattern"] != "-" and re.search(r["pattern"], low)), None)
        if not r:
            return None
        better = f". Надёжнее: {r['better']}" if r["better"] != "—" else ""
        return out("no_method", r["why"] + better, "" if r["source"] == "—" else r["source"])

    def extra(self) -> dict:
        """Что нашли навыки, а в отчёте лаборатории не названо."""
        genes = [h for h in self.d.screening["findings"]
                 if h["tier"] in STRONG and self.d.visible(h["gene"]) and h["gene"] not in self.said_genes]
        drugs = {}
        for g in self.d.drugs():
            if self.d.visible(g["gene"]):
                names = sorted({x["drug"] for x in g["drugs"]} - self.said_drugs)
                if names:
                    drugs[g["gene"]] = {"phenotype": report.phenotype(g), "drugs": [report.DRUGS.get(n, n) for n in names]}
        return {"findings": [{k: h[k] for k in ("gene", "rsid", "genotype", "tier")} for h in genes], "drugs": drugs}


def out(status: str, why: str, source: str = "") -> dict:
    return {"status": status, "why": why, "source": source}


# ---------- противоречия внутри отчёта ----------

def inside(items: list[dict], heads: list[str]) -> list[str]:
    """Где отчёт спорит сам с собой. Генотипы для этого не нужны."""
    out_, high = [], re.compile(r"высок\w*\s+риск")
    name = lambda i: "«" + re.sub("[«»]", "", i["text"]).rstrip(". ") + f"» (п. {i['n']})"  # noqa: E731
    for i in items:
        head = heads[i["head"]] if i["head"] >= 0 else ""
        if not (high.search(norm(head)) or high.search(norm(i["text"]))):
            continue
        small = [p[0] for p in PERCENT.finditer(i["text"]) if float(re.sub(r"[\s%]", "", p[0]).replace(",", ".")) <= SMALL_PERCENT]
        if small and i["status"] != "consent":
            out_.append(f"Назван высоким риском, а указано {small[0]}: {name(i)}")
    for k, head in enumerate(heads):
        said, real = re.findall(r"\d+", head), sum(i["head"] == k for i in items)
        if len(said) == 1 and real and int(said[0]) != real:
            out_.append(f"В заголовке «{head.rstrip('. ')}» обещано {said[0]}, перечислено {real}")
    same: dict[tuple, list[dict]] = {}
    for i in items:
        if i["status"] in ("confirmed", "differs") and "manual" not in i:
            same.setdefault((i["why"], i["source"]), []).append(i)
    for group in same.values():
        if len({i["status"] for i in group}) > 1:
            out_.append("Об одном и том же сказано по-разному: " + "; ".join(map(name, group)))
    return out_


# ---------- ручной разбор ----------

def apply_review(path: Path, items: list[dict]) -> list[str]:
    """Вносит итоги агента. Строка с ошибкой останавливает работу: иначе вывод уйдёт не к тому пункту."""
    if not path.is_file():
        return []
    with open(path, encoding="utf-8") as fh:
        table = csv.DictReader((x for x in fh if x[:1] != "#"), delimiter="\t", quoting=csv.QUOTE_NONE)
        lines = list(table)
        if tuple(table.fieldnames or ()) != REVIEW_HEAD:
            raise vg.InputError(f"{path}: нужны столбцы {', '.join(REVIEW_HEAD)} через табуляцию")
    by_n = {str(i["n"]): i for i in items}
    skipped = []
    for r in lines:
        n, verdict, why, source = ((r[k] or "").strip() for k in ("n", "verdict", "why", "source"))
        if not verdict:
            continue
        i = by_n.get(n)
        if i is None or norm(r["claim"] or "") != norm(i["text"]):
            raise vg.InputError(f"{path}: пункт {n or 'без номера'} не совпадает с отчётом: номер или текст другие. "
                                "Исправить строку; если пришёл новый отчёт, переименовать старый файл разбора")
        if norm(verdict) not in VERDICTS:
            raise vg.InputError(f"{path}: пункт {n}: итог «{verdict}», а нужен один из: {', '.join(VERDICTS)}")
        status = VERDICTS[norm(verdict)]
        if not why or status != "no_method" and not re.match(r"https?://\S+$|п\. \d+$", source):
            raise vg.InputError(f"{path}: пункт {n}: нужны объяснение и источник (ссылка или «п. 7», если спорят два пункта отчёта)")
        if i["status"] == "consent":
            skipped.append(n)
            continue
        i.update(auto=i["status"], status=status, why=why.rstrip(". "), source=source, manual=True)
    return skipped


def write_review(path: Path, items: list[dict]) -> int:
    """Заготовка для пунктов, которые скрипт не узнал. Файл, где уже есть итоги, не трогает."""
    todo = [i for i in items if i["status"] == "unknown"]
    started = path.is_file() and any(len(c := x.split("\t")) > 2 and c[2].strip() for x in
                                     path.read_text(encoding="utf-8").splitlines() if x[:1] != "#" and x[:2] != "n\t")
    if todo and not started:
        note = ("# Разобрать каждый пункт. verdict: " + ", ".join(VERDICTS) + ".\n"
                "# why — что видно в файле и чем это обосновано; source — ссылка или «п. 7», если спорят два пункта отчёта.\n"
                "# Можно добавить строку для любого другого пункта: номер и текст взять из lab_check.json.\n")
        clean = [i["text"].replace("\t", " ") for i in todo]
        path.write_text(note + "\t".join(REVIEW_HEAD) + "\n"
                        + "".join(f"{i['n']}\t{c}\t\t\t\n" for i, c in zip(todo, clean)), encoding="utf-8")
    return len(todo)


# ---------- вывод ----------

def to_markdown(name: str, items: list[dict], heads: list[str], extra: dict, d: report.Data, own: list[str]) -> str:
    count = {s: sum(i["status"] == s for i in items) for s in STATUS}
    text = ["# Сверка с отчётом лаборатории", "",
            "> Результат навыка `lab_report_check`. Не диагноз и не назначение.", "",
            f"- Отчёт: {name}, пунктов {len(items)}", f"- Файл генотипов: {d.screening['sample'].get('source')}",
            "- " + ", ".join(f"{STATUS[s].lower()}: {n}" for s, n in count.items() if n), ""]
    if any(PERCENT.search(i["text"]) for i in items):
        text += ["Проценты лаборатории сверить нельзя: по ним самим не видно, вероятность это или место среди людей.", ""]
    for status, title in STATUS.items():
        groups: dict[tuple, list[str]] = {}
        for i in items:
            if i["status"] == status:
                why = i["why"] + (". Разобрано вручную" if "manual" in i else "")
                groups.setdefault((why, i["source"]), []).append(f"{i['text'].rstrip('. ')} (п. {i['n']})")
        if not groups:
            continue
        text += [f"## {title}", ""]
        for (why, source), claims in groups.items():
            link = f" [Источник]({source})" if source.startswith("http") else f" См. {source}." if source else ""
            text.append(f"- **{'; '.join(claims)}.** {why}." + link)
        text.append("")
        if status == "differs" and own:
            text += own_md(own)
    if own and not count["differs"]:
        text += own_md(own)
    if extra["findings"] or extra["drugs"]:
        text += ["## Нашёл навык, а в отчёте не названо", ""]
        for h in extra["findings"]:
            text.append(f"- {h['gene']} {h['rsid']}, {h['genotype']}: {TIER[h['tier']]}. Подробности в `screening.md`.")
        for gene, x in extra["drugs"].items():
            text.append(f"- {gene}, {x['phenotype']}. Касается также: {', '.join(x['drugs'])}.")
        text.append("")
    if heads:
        text += ["Строки, принятые за заголовки: " + "; ".join(h.rstrip(". ") for h in heads) + ".", ""]
    note = report.consent_note(d)
    return "\n".join(text + ([note, ""] if note else []))


def own_md(own: list[str]) -> list[str]:
    return ["## Отчёт противоречит сам себе", "", *(f"- {x}." for x in own), ""]


def load_genotypes(path, wanted: set[str], markers: list[dict]) -> dict:
    """Строки файла по rsID, а маркеры ещё и по позиции: чип может называть их иначе."""
    at = {(m["chrom"], int(m["pos38"])): m["rsid"] for m in markers}
    found: dict[str, list] = {}
    _, table = vg.read_table(path)
    for g in table:
        names = {i for i in g.id.split(";") if i in wanted}
        if (g.chrom38, g.pos38) in at:
            names.add(at[g.chrom38, g.pos38])
        for name in names:
            found.setdefault(name, []).append(g)
    return found


def main() -> int:
    ap = argparse.ArgumentParser(description="Сверка отчёта лаборатории с результатами навыков")
    ap.add_argument("report", help="отчёт лаборатории: .docx, .pdf, .html, .txt")
    ap.add_argument("--genetic", required=True, help="каталог с intake.json, screening.json, genotypes.tsv.gz")
    ap.add_argument("--drugs", help="каталог с pgx.json; по умолчанию тот же")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--consent-sensitive", action="store_true",
                    help="человек подтвердил, что хочет знать результаты по генам из списка SENSITIVE")
    ap.add_argument("--review", help=f"итоги ручного разбора; по умолчанию {REVIEW} в --out-dir")
    a = ap.parse_args()

    items, heads = split_items(read_lines(Path(a.report)))
    if not items:
        raise vg.InputError(f"{a.report}: ни одного пункта не найдено")
    data = report.Data(a.genetic, a.drugs or a.genetic, a.consent_sensitive)
    markers = rows("markers.tsv")
    wanted = {m["rsid"] for m in markers} | {x for i in items for x in check.RSID.findall(i["text"])}
    genotypes = load_genotypes(Path(a.genetic) / "genotypes.tsv.gz", wanted, markers)
    checked_path = Path(a.genetic) / "screening_checked.tsv"
    checked = rows(checked_path.name, checked_path.parent)

    c = Checker(data, checked, genotypes, markers)
    results = [{**i, **c.item(i["text"], i["section"])} for i in items]
    extra = c.extra()
    where = Path(a.out_dir)
    where.mkdir(parents=True, exist_ok=True)
    review = Path(a.review) if a.review else where / REVIEW
    skipped = apply_review(review, results)
    own = inside(results, heads)
    left = write_review(review, results)
    (where / "lab_check.json").write_text(json.dumps(
        {"report": Path(a.report).name, "report_sha256": hashlib.sha256(Path(a.report).read_bytes()).hexdigest(),
         "genotypes": data.screening["sample"].get("source"), "clinvar": data.screening.get("clinvar", {}).get("fileDate"), "items": results, "headings": heads, "inside": own,
         "extra": extra, "unresolved": left, "consent_sensitive": data.consent}, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (where / "lab_check.md").write_text(to_markdown(Path(a.report).name, results, heads, extra, data, own), encoding="utf-8")
    for status, title in STATUS.items():
        n = sum(r["status"] == status for r in results)
        if n:
            print(f"{title}: {n}")
    if data.pgx is None or c.drug_genes is None:
        print("  ! Лекарства не сверены: нет свежего pgx.json, запустить pgx.py call")
    if own:
        print(f"Отчёт противоречит сам себе: {len(own)}")
    if skipped:
        print(f"  ! Без согласия не показаны пункты: {', '.join(skipped)}")
    if left:
        print(f"  ! Разобрать вручную: {left}. Записать итоги в {review} и запустить ещё раз")
    print(f"Записано: {where}/lab_check.md, lab_check.json")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, OSError) as e:
        sys.exit(f"ошибка: {e}")
