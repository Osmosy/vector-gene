# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Собирает REPORT.md для человека и doctor.html для врача из результатов других навыков.

  uv run report.py --genetic data/patient/genetic --drugs data/patient/drugs --out-dir data/patient/reports

Все числа и генотипы берутся из JSON, поэтому руками их переписывать не нужно. Места, где нужно
объяснение агента, отмечены [ПОЯСНИТЬ: …]. Готовый текст проверить check_report.py.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import html
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
for part in ("interpretation_rules/scripts", "_lib"):
    sys.path.insert(0, str(HERE.parents[2] / part))
import freshness  # noqa: E402
import rules  # noqa: E402

NAMED = [t for t in rules.TIERS if t not in ("common", "weak", "unchecked")]
# Эти пояснения правил повторяют фразу из PLAIN.
REPEATED = ("Рецессивное наследование, вторая копия", "Рекомендации для бесспорно", "Меняет вероятность, а не")
PLAIN = {
    "matches": "Генотип подходит под тип наследования болезни. Это ещё не диагноз: сначала вариант подтверждают "
               "клиническим тестом, потом врач решает, что он значит.",
    "check": "ClinVar считает вариант патогенным, но по одному этому генотипу вывод делать нельзя.",
    "carrier": "Одна копия гена с вариантом, вторая обычная. По данным файла это носительство, а не болезнь. "
               "Для ребёнка важно, есть ли у второго родителя любой патогенный вариант в этом же гене, "
               "поэтому партнёру нужен анализ всего гена, а не одной точки.",
    "low_penetrance": "Вариант немного меняет вероятность болезни и сам её не вызывает.",
    "conflicting": "Лаборатории не согласны, вреден ли вариант. Выводы для бесспорных мутаций этого гена сюда "
                   "не переносятся.",
}
LAB_TITLE = "Сверка с личным кабинетом"
MOI = {"AR": "рецессивное", "AD": "доминантное", "XL": "сцепленное с X", "MT": "по материнской линии", "YL": "Y-сцепленное"}


def drug_names() -> dict[str, str]:
    path = HERE.parents[2] / "pharmacogenomics" / "references" / "drugs_ru.tsv"
    rows = (x.rstrip("\n").split("\t") for x in path.read_text(encoding="utf-8").splitlines() if x[:1] != "#")
    return {r[0]: r[1] for r in rows if len(r) == 2}


DRUGS = drug_names()


def load(directory, name: str) -> dict | None:
    path = Path(directory) / name if directory else None
    return json.loads(path.read_text(encoding="utf-8")) if path and path.is_file() else None


def lab_files(reports) -> list[Path]:
    """Выписки из личного кабинета: файлы lab.* в каталоге отчётов."""
    folder = Path(reports) if reports else None
    return sorted(folder.glob("lab.*")) if folder and folder.is_dir() else []


def pct(x: float) -> str:
    """Доля в процентах; у редких вариантов больше знаков, чтобы 0,04 % не превратились в ноль."""
    p = 100 * x
    text = f"{p:.1f}" if p >= 1 or p == 0 else f"{p:.2g}" if p >= 0.0001 else f"{p:.6f}"
    return text.replace(".", ",") + " %"


def low_call_warning(i: dict) -> str:
    if i.get("platform") == "chip" and (i.get("call_rate") or 0) < 0.95:
        return (f"Файл прочитан плохо: {pct(i['call_rate'])}. Находки могут быть ошибкой, "
                "выводы делать только после повторного анализа")
    return ""


def outdated_warning(d: Data) -> str:
    if not d.outdated:
        return ""
    return ("Данные устарели: " + "; ".join(d.outdated) + ". Обновить справочники (fetch_refs.py) и пересчитать, "
            "до этого выводы предварительные")


def sex_line(i: dict) -> str:
    verdict = (i.get("sex") or {}).get("verdict")
    text = {"XX": "совместимо с XX", "XY": "совместимо с XY"}.get(verdict, "не определён")
    return (f"Половые хромосомы по файлу: {text}. Если это не так, файл чужой или перепутан, "
            "и выводам верить нельзя")


def variant_name(h: dict) -> str:
    return h.get("hgvs") or f"{h['chrom']}:{h['pos']}{h['ref']}>{h['alt']}"


def clinvar_text(h: dict) -> str:
    return h["clnsig"].replace("_", " ")


class Data:
    """Все результаты вместе и то, что из них можно показать без согласия."""

    def __init__(self, genetic, drugs, consent: bool, reports=None):
        self.intake = load(genetic, "intake.json")
        self.screening = load(genetic, "screening.json")
        if not self.intake or not self.screening:
            raise FileNotFoundError(f"в {genetic} нужны intake.json и screening.json: сначала genotype_intake и local_screening")
        self.coverage = load(genetic, "coverage.json")
        self.gwas = load(genetic, "gwas.json")
        self.pgs = load(genetic, "pgs.json")
        self.pgx = load(drugs, "pgx.json")
        self.consent = consent
        self.lab, self.lab_problem = self.load_lab(reports)
        self.outdated = self.check_releases()
        self.missing = [skill for value, skill in ((self.coverage, "coverage_report"), (self.pgx, "pharmacogenomics"),
                                                   (self.gwas, "common_disease_risk")) if value is None]

    def check_releases(self) -> list[str]:
        """Старые выпуски и числа, посчитанные по разным выпускам."""
        used = self.screening.get("clinvar", {}).get("fileDate")
        out = [freshness.problem("ClinVar", used)]
        if self.pgx:
            out.append(freshness.problem("PharmCAT", self.pgx.get("pharmcat_tables")))
        other = (self.coverage or {}).get("clinvar", {}).get("fileDate")
        if other and other != used:
            out.append(f"находки посчитаны по ClinVar {used}, а покрытие по {other}: пересчитать по одному выпуску")
        return [x for x in out if x]

    def load_lab(self, reports) -> tuple[dict | None, str]:
        """Сверка с личным кабинетом и причина, по которой показать её нельзя."""
        files, lab = lab_files(reports), load(reports, "lab_check.json")
        if lab is None:
            return None, f"выписка есть ({files[0].name}), а результата `lab_check.py` нет" if files else ""
        if bool(lab.get("consent_sensitive")) and not self.consent:
            return None, "сверка сделана с согласием на скрытые гены, а отчёт собирается без него"
        if "inside" not in lab or any("n" not in i for i in lab["items"]):
            return None, "сверка сделана старой версией `lab_check.py`"
        if lab.get("genotypes") != self.screening.get("sample", {}).get("source"):
            return None, "сверка сделана по другому файлу генотипов"
        if lab.get("clinvar", self.screening.get("clinvar", {}).get("fileDate")) != self.screening.get("clinvar", {}).get("fileDate"):
            return None, "сверка сделана по другому выпуску ClinVar"
        if files and lab.get("report_sha256") not in {hashlib.sha256(p.read_bytes()).hexdigest() for p in files}:
            return None, "выписка изменилась после сверки"
        return lab, ""

    def visible(self, gene: str) -> bool:
        return self.consent or gene not in rules.SENSITIVE

    def findings(self, tier: str) -> list[dict]:
        return [h for h in self.screening["findings"] if h["tier"] == tier and self.visible(h["gene"])]

    def tested(self) -> tuple[int, int]:
        s = self.screening["stats"]
        read = sum(s.get(k, 0) for k in ("variant", "reference", "reference_alt_differs", "other_allele"))
        return read, sum(s.values())

    def drugs(self) -> list[dict]:
        return [g for g in (self.pgx or {}).get("genes", ()) if g["drugs"]]

    def gaps(self) -> list[dict]:
        """Гены, по которым норму предполагать нельзя."""
        listed = ("DPYD", "RYR1", "CFTR", "G6PD")
        return [g for g in (self.pgx or {}).get("genes", ()) if self.visible(g["gene"]) and (
            g["tier1_missing"] or not g["called"] or g["provisional"] or not g["diplotypes"] and g["gene"] not in listed)]


def consent_note(d: Data) -> str:
    """Одинаковая фраза при любом результате: иначе само её появление выдавало бы находку."""
    if d.consent:
        return ""
    return ("Результаты по генам " + ", ".join(sorted(rules.SENSITIVE)) + " здесь не показаны: согласие узнать их не "
            "записано. Эта строка стоит всегда и не означает, что в них что-то найдено.")


# ---------- отчёт для человека ----------

def finding_md(h: dict) -> list[str]:
    moi = ", ".join(MOI.get(m, m) for m in h["moi"]) or "не найдено"
    af = "нет данных" if h["af"] is None else pct(h["af"])
    parts = [x.replace("_", " ") for x in h["disease"].split("|") if x not in ("not_provided", "not_specified")]
    if len(parts) > 5:
        disease = "; ".join(parts[:5]) + (f"; ещё {len(parts) - 5} — полный список в "
                                           f"[записи ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/{h['id']}/)")
    else:
        disease = "; ".join(parts)
    out = [f"#### {h['gene'] or 'Ген не указан'}, {h['rsid'] or 'ClinVar ' + h['id']}", "", PLAIN[h["tier"]], "",
           f"- **За что отвечает ген:** [ПОЯСНИТЬ: {h['gene']}, со ссылкой на источник]",
           f"- **Вариант:** `{variant_name(h)}`, генотип {h['genotype']} ({h['zygosity']})",
           f"- **ClinVar {h['id']}:** {clinvar_text(h)}, звёзд {h['stars']} из 4",
           f"- **Болезнь в ClinVar:** {disease or 'не указана'}",
           f"- **Наследование:** {moi}. **Частота варианта:** {af}"]
    out += [f"- {w}" for w in h["why"] if not w.startswith(REPEATED)]
    out += [f"- **Проверить:** {c}" for c in h["confirm"]]
    return out + [""]


def short_list(d: Data) -> list[str]:
    read, total = d.tested()
    n = {t: len(d.findings(t)) for t in NAMED}
    out = [f"- Файл проверил {read} из {total} известных патогенных вариантов ({pct(read / max(1, total))}). "
           "Об остальных он не говорит ничего."]
    titles = (("matches", "Вариантов, подходящих под болезнь по типу наследования"), ("check", "Вариантов, которые нужно уточнить"),
              ("carrier", "Носительств"), ("conflicting", "Спорных вариантов"),
              ("low_penetrance", "Вариантов с небольшим влиянием на риск"))
    out += [f"- {title}: {n[t]} ({', '.join(dict.fromkeys(h['gene'] for h in d.findings(t)))})" for t, title in titles if n[t]]
    if not any(n.values()):
        out.append("- Среди проверенных вариантов находок нет.")
    if d.drugs():
        out.append("- Показать врачу до назначения лекарств: " + ", ".join(g["gene"] for g in d.drugs()))
    return out


def todo(d: Data) -> list[str]:
    out = []
    confirm = [h["gene"] for t in ("matches", "check", "carrier") for h in d.findings(t) if h["confirm"]]
    if confirm:
        out.append(f"Подтвердить в клинической лаборатории: {', '.join(dict.fromkeys(confirm))}.")
    carrier = [h["gene"] for h in d.findings("carrier")]
    if carrier:
        out.append(f"Если планируются дети, спросить генетика об анализе всего гена у партнёра: {', '.join(dict.fromkeys(carrier))}.")
    if d.findings("conflicting") or d.findings("low_penetrance"):
        out.append("Спорные варианты по одному файлу не оценить: их значение может уточниться в новых выпусках ClinVar.")
    if d.drugs():
        out.append("Отдать врачу страницу doctor.html, прежде всего раздел о лекарствах. Самостоятельно лечение не менять.")
    return out or ["Обязательных шагов по этому файлу нет. Обычные обследования по возрасту остаются в силе."]


def report_md(d: Data, today: str) -> str:
    i = d.intake
    out = []
    if warn := low_call_warning(i):
        out += [f"> **{warn}**", ""]
    if warn := outdated_warning(d):
        out += [f"> **{warn}.**", ""]
    out += ["# Отчёт по генетическому файлу", "",
            f"Дата: {today}. Файл: {i['source']}, {'чип' if i['platform'] == 'chip' else 'секвенирование'}.", "",
            "> Это разбор файла, а не медицинское заключение. Находки чипа до клинического теста — гипотезы.", "",
            "## Коротко", "", *short_list(d), ""]
    if note := consent_note(d):
        out += [f"> {note}", ""]
    out += ["## Качество файла", "", f"- Маркеров {i['total']}, прочитано {pct(i['call_rate'])}, сборка {i['build']}",
            f"- {sex_line(i)}"]
    out += [f"- {n}" for n in i["notes"]] + [""]

    groups = [(t, d.findings(t)) for t in NAMED]
    out += ["## Находки", ""]
    if not any(g for _, g in groups):
        out += ["Среди проверенных вариантов находок нет.", ""]
    for tier, group in groups:
        if group:
            out += [f"### {rules.TIERS[tier]}", ""]
            for h in group:
                out += finding_md(h)
    weak, common = d.findings("weak"), d.findings("common")
    if weak:
        out += ["Варианты, которые кто-то назвал значимыми, но не привёл критериев (0 звёзд): "
                + ", ".join(f"{h['gene']} {h['rsid']} {h['genotype']}".replace("  ", " ") for h in weak)
                + (". Выводов по ним нет, подробности в `screening.md`." if d.consent else ". Выводов по ним нет."), ""]
    if common:
        out += [f"Частых маркеров, которые есть у многих здоровых людей: {len(common)}."
                + (" Они в `screening.md`." if d.consent else ""), ""]

    if d.pgx:
        out += drugs_md(d)
    if d.coverage:
        out += coverage_md(d)
    if d.pgs or d.gwas:
        out += risk_md(d)
    out += lab_md(d)

    out += ["## Чего этот файл не показывает", "",
            "- Крупные делеции и дупликации, повторы и перестройки: SMN1 (спинальная мышечная атрофия), CYP21A2, CYP2D6.",
            "- HLA-типы и резус-фактор: для них нужны отдельные анализы.",
            "- Варианты, которых нет в файле. Фраза «не найдено» относится только к прочитанному."]
    out += [f"- Раздел `{m}` не построен: навык не запускали." for m in d.missing]
    out += ["", "## Что сделать", "", *(f"{n}. {t}" for n, t in enumerate(todo(d), 1)), "",
            "## Источники", "", *(f"- {s}" for s in sources(d)), ""]
    return "\n".join(out)


def drugs_md(d: Data) -> list[str]:
    out = ["## Лекарства", ""]
    for g in d.drugs():
        names = sorted({DRUGS.get(x["drug"], x["drug"]) for x in g["drugs"]})
        out += [f"### {g['gene']}: {diplotype(g)}", "",
                f"Фенотип: {phenotype(g)}. Рекомендации CPIC или DPWG меняют назначение для препаратов: "
                + ", ".join(names) + ". Что именно менять, решает врач.", ""]
    if not d.drugs():
        out += ["Среди прочитанных генов нет таких, которые меняют назначение по CPIC или DPWG.", ""]
    else:
        out += ["Если вы принимаете что-то из этого списка, сами не отменяйте и дозу не меняйте: "
                "покажите раздел врачу.", ""]
    if d.gaps():
        out += ["Файл не позволяет сделать вывод полностью или частично: "
                + ", ".join(g["gene"] for g in d.gaps()) + ". Норму по ним не предполагать.", ""]
    return out


def diplotype(g: dict) -> str:
    return " или ".join(g["diplotypes"][:3]) + (" и другие" if len(g["diplotypes"]) > 3 else "") or "не определён"


def phenotype(g: dict) -> str:
    sys.path.insert(0, str(HERE.parents[2] / "pharmacogenomics" / "scripts"))
    import pgx
    return pgx.phenotype_text(g)


def coverage_md(d: Data) -> list[str]:
    genes = d.coverage["genes"]
    known, read = sum(g["known"] for g in genes), sum(g["read"] for g in genes)
    out = ["## Что проверено и не найдено", "",
           f"В {len(genes)} генах из списка ACMG SF v3.3 прочитано {read} из {known} известных патогенных вариантов "
           f"({pct(read / max(1, known))}). Этого мало, чтобы исключить болезни из списка"
           + (": по генам см. `coverage.md`." if d.consent else "."), ""]
    rows = [v for v in d.coverage["variants"] if d.visible(v["gene"])]
    clean = [v for v in rows if v["kind"] == "reference"]
    blind = [v for v in rows if v["kind"] in ("nocall", "absent")]
    tag = lambda v: f"{v['gene']} {v['name'].split(', ')[-1]}"  # noqa: E731
    out += [f"Частые в России варианты, прочитан эталон ({len(clean)}): " + (", ".join(map(tag, clean)) or "нет") + ".", "",
            f"Не прочитаны или отсутствуют в файле, вывода нет ({len(blind)}): " + (", ".join(map(tag, blind)) or "нет") + ".", ""]
    return out


def risk_md(d: Data) -> list[str]:
    out = ["## Частые болезни", "",
           "Гены здесь меняют вероятность на проценты. Возраст, давление, вес, курение и семейная история значат больше.", ""]
    if d.pgs:
        sys.path.insert(0, str(HERE.parents[2] / "common_disease_risk" / "scripts"))
        import pgs
        shown = [s for s in d.pgs["scores"] if s["shown"]]
        for s in shown:
            out.append(f"- **{s['name']}{pgs.SEX_RU.get(s['sex'], '')}:** {pgs.wording(s)}; место {s['percentile']:.0f} из 100, "
                       f"вероятный диапазон {s['interval'][0]:.0f}–{s['interval'][1]:.0f}")
        hidden = [s["name"] for s in d.pgs["scores"] if not s["shown"]]
        if hidden:
            out.append(f"- Не посчитано, в файле слишком мало нужных точек: {', '.join(hidden)}.")
        out.append("")
    if d.gwas:
        out += ["Отдельные маркеры и их сравнение со средним — в `gwas.md`. Сами по себе они не прогноз.", ""]
    return out


def lab_groups(lab: dict) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for i in lab["items"]:
        out.setdefault(i["status"], []).append(i)
    return out


def lab_counts(lab: dict) -> str:
    g = lab_groups(lab)
    names = (("confirmed", "совпало"), ("weak", "слабая подсказка"), ("not_supported", "не подтверждается"),
             ("differs", "противоречие"), ("unseen", "файл не показывает"), ("no_method", "проверить нечем"),
             ("consent", "не показано без согласия"), ("unknown", "не разобрано"))
    return f"Пунктов {len(lab['items'])}: " + ", ".join(f"{name} — {len(g[s])}" for s, name in names if s in g)


def claim(i: dict) -> str:
    """Слова лаборатории в кавычках: это её вывод, а не наш."""
    return "«" + re.sub("[«»]", "", i["text"]).rstrip(". ") + f"» (п. {i['n']})"


def lab_link(i: dict) -> str:
    """Ссылка на источник; «п. 7» значит, что спорят два пункта отчёта."""
    s = i.get("source") or ""
    return f" [Источник]({s})" if s.startswith("http") else f" См. {s}." if s else ""


def lab_md(d: Data) -> list[str]:
    """Раздел есть всегда: видно и противоречия, и то, что сверки не было."""
    out = [f"## {LAB_TITLE}", ""]
    if d.lab is None:
        return out + [f"**Сверка не сделана:** {d.lab_problem}." if d.lab_problem else
                      "Выписки из личного кабинета лаборатории нет, сверять было не с чем.", ""]
    g = lab_groups(d.lab)
    out += [lab_counts(d.lab) + ".", "", "### Где лаборатория и файл расходятся", ""]
    out += [f"- **{claim(i)}.** {i['why']}." + lab_link(i) for i in g.get("differs", ())] or ["Таких пунктов не найдено."]
    if d.lab["inside"]:
        out += ["", "### Где отчёт лаборатории противоречит сам себе", "", *(f"- {x}." for x in d.lab["inside"])]
    if g.get("confirmed"):
        out += ["", "Совпало: " + "; ".join(claim(i) for i in g["confirmed"]) + "."]
    if g.get("unknown"):
        out += ["", "**Не разобрано вручную:** " + "; ".join(claim(i) for i in g["unknown"]) + "."]
    return out + ["", "Все пункты с объяснениями — в `lab_check.md`. Сами по себе проценты лаборатории не прогноз.", ""]


def lab_html(d: Data) -> list[str]:
    e = lambda x: html.escape(str(x))  # noqa: E731
    out = [f"<h2>{LAB_TITLE}</h2>"]
    if d.lab is None:
        return out + [f"<p class=lead><b>Сверка не сделана:</b> {e(d.lab_problem.replace('`', ''))}.</p>" if d.lab_problem else
                      "<p class=muted>Выписки из личного кабинета лаборатории нет, сверка не делалась.</p>"]
    g = lab_groups(d.lab)
    out.append(f"<p>{e(lab_counts(d.lab))}.</p>")
    rows = []
    for i in g.get("differs", ()):
        s = i.get("source") or ""
        link = f" <a href='{e(s)}'>Источник</a>" if s.startswith("http") else f" См. {e(s)}." if s else ""
        rows.append([e(claim(i)), e(i["why"]) + "." + link])
    out.append(table(["Лаборатория", "Файл и рекомендации"], rows) if rows else "<p>Противоречий с файлом не найдено.</p>")
    if d.lab["inside"]:
        out.append("<p><b>Отчёт лаборатории противоречит сам себе:</b> " + e("; ".join(d.lab["inside"])) + ".</p>")
    if g.get("unknown"):
        out.append("<p><b>Не разобрано вручную:</b> " + e("; ".join(claim(i) for i in g["unknown"])) + ".</p>")
    return out


def sources(d: Data) -> list[str]:
    out = [f"ClinVar, выпуск {d.screening['clinvar'].get('fileDate', 'дата не указана')}", "Тип наследования: GenCC"]
    if d.pgx:
        out.append(f"Фармакогенетика: таблицы PharmCAT {d.pgx['pharmcat_tables']}, данные ClinPGx (CC BY-SA 4.0)")
    if d.coverage:
        out.append("Список генов: ACMG SF v3.3, Genet Med 2025;27:101454")
    if d.gwas:
        out.append("Каталог GWAS (NHGRI-EBI)")
    if d.pgs:
        out.append("PGS Catalog: " + "; ".join(s["pgs_id"] for s in d.pgs["scores"]))
    return out


# ---------- страница для врача ----------

STYLE = """
@page{size:A4;margin:14mm}
*{box-sizing:border-box}
body{font:14px/1.45 system-ui,-apple-system,"Segoe UI",Roboto,Arial,sans-serif;color:#1b1f24;background:#fff;
margin:0 auto;padding:20px;max-width:900px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:16px;margin:22px 0 8px;border-bottom:1px solid #c9d1d9;padding-bottom:4px}
p{margin:6px 0}.lead{border-left:4px solid #b45309;padding:6px 12px;background:#fff7ed}
.wrap{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:13px}
th,td{border:1px solid #c9d1d9;padding:6px 8px;text-align:left;vertical-align:top}th{background:#f3f5f7}
tr{break-inside:avoid}code{font-family:ui-monospace,Consolas,monospace;font-size:12px;overflow-wrap:anywhere}
a{color:#0b5cad}.muted{color:#57606a}
@media print{body{padding:0;max-width:none;font-size:11pt}a{color:inherit}}
"""


def table(head: list[str], rows: list[list[str]]) -> str:
    """Ячейки уже экранированы."""
    return ("<div class=wrap><table><thead><tr>" + "".join(f"<th>{h}</th>" for h in head) + "</tr></thead><tbody>"
            + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows) + "</tbody></table></div>")


def drug_cell(drugs: list[dict]) -> str:
    """Препарат, ссылки на рекомендации и другие гены, без которых рекомендация неполна."""
    by_name: dict[str, list[dict]] = {}
    for x in drugs:
        by_name.setdefault(DRUGS.get(x["drug"], x["drug"]), []).append(x)
    lines = []
    for name, group in sorted(by_name.items()):
        links = ", ".join(f"<a href='https://www.clinpgx.org/guidelineAnnotation/{html.escape(x['guideline'])}'>"
                          f"{html.escape(x['source'])}</a>" for x in group)
        partners = sorted({p for x in group for p in x["with"]})
        lines.append(f"{html.escape(name)} ({links})" + (f", с учётом {html.escape(', '.join(partners))}" if partners else ""))
    return "<br>".join(lines)


def doctor_html(d: Data, today: str) -> str:
    e = lambda x: html.escape(str(x))  # noqa: E731
    i, (read, total) = d.intake, d.tested()
    chip = i["platform"] == "chip"
    body = []
    if warn := low_call_warning(i):
        body.append(f"<p class=lead><b>{e(warn)}</b></p>")
    if warn := outdated_warning(d):
        body.append(f"<p class=lead><b>{e(warn)}.</b></p>")
    body += ["<h1>Генетические данные: сводка для врача</h1>",
             f"<p class=muted>{e(today)}. Файл {e(i['source'])}, {'SNP-чип' if chip else 'секвенирование'}, "
             f"сборка {e(i['build'])}, прочитано {pct(i['call_rate'])} из {i['total']} маркеров.</p>",
             f"<p class=muted>{e(sex_line(i))}.</p>"]
    if chip:
        body.append("<p class=lead><b>Данные чипа, не клинический тест.</b> До решений о лечении и обследовании "
                    "варианты подтвердить секвенированием. Для вариантов с частотой ниже 0,001 % находки чипов чаще "
                    "ложные (<a href='https://www.bmj.com/content/372/bmj.n214'>BMJ 2021;372:n214</a>).</p>")
    rows = [[f"<b>{e(h['gene'])}</b><br><span class=muted>{e(h['rsid'])}</span>",
             f"<code>{e(variant_name(h))}</code><br>{e(h['genotype'])}, {e(h['zygosity'])}",
             f"{e(clinvar_text(h))}<br><a href='https://www.ncbi.nlm.nih.gov/clinvar/variation/{e(h['id'])}/'>"
             f"VCV{int(h['id']):09d}</a>, звёзд {h['stars']}" if str(h["id"]).isdigit() else e(clinvar_text(h)),
             e(", ".join(h["moi"]) or "не найдено"), e("нет данных" if h["af"] is None else pct(h["af"])),
             e(rules.TIERS[t])]
            for t in NAMED for h in d.findings(t)]
    body.append("<h2>Варианты</h2>")
    body.append(table(["Ген", "Вариант (GRCh38)", "ClinVar", "Наследование", "Частота", "Как понимать"], rows) if rows
                else "<p>Среди проверенных вариантов находок нет.</p>")
    body.append(f"<p class=muted>Проверено {read} из {total} патогенных вариантов ClinVar ({pct(read / max(1, total))}), "
                f"выпуск {e(d.screening['clinvar'].get('fileDate', 'без даты'))}. Отсутствие находки болезнь не исключает.</p>")
    if note := consent_note(d):
        body.append(f"<p class=muted>{e(note)}</p>")
    if d.pgx:
        body.append("<h2>Фармакогенетика</h2>")
        rows = [[f"<b>{e(g['gene'])}</b>", e(diplotype(g)), e(phenotype(g)),
                 drug_cell(g["drugs"])] for g in d.drugs()]
        body.append(table(["Ген", "Диплотип", "Фенотип", "Препараты, для которых есть рекомендация"], rows) if rows
                    else "<p>Генов, меняющих назначение по CPIC или DPWG, среди прочитанных нет.</p>")
        gaps = [f"{e(g['gene'])}" + (f" ({e(', '.join(t['allele'] for t in g['tier1_missing'][:6]))})" if g["tier1_missing"] else "")
                for g in d.gaps()]
        if gaps:
            body.append("<p><b>Не определено полностью или частично:</b> " + ", ".join(gaps)
                        + ". CYP2D6 и HLA по этому файлу не определяются.</p>")
        body.append("<p class=muted>Фаза расчётная, диплотипы предположительные. Дозы не приводятся: они в рекомендациях "
                    "по ссылкам.</p>")
    if d.coverage:
        genes = d.coverage["genes"]
        known, seen = sum(g["known"] for g in genes), sum(g["read"] for g in genes)
        body.append("<h2>Покрытие</h2>")
        body.append(f"<p>Гены ACMG SF v3.3: прочитано {seen} из {known} патогенных вариантов ({pct(seen / max(1, known))}). "
                    "Делеции и дупликации не оценивались. Файл не заменяет секвенирование при показаниях.</p>")
    body += lab_html(d)
    body.append("<h2>Как получено</h2><p class=muted>" + "; ".join(e(s) for s in sources(d))
                + ". Обработка автоматическая, репозиторий Osmosy/vector-gene. Не медицинское заключение.</p>")
    return ("<!doctype html>\n<html lang=ru>\n<head>\n<meta charset=utf-8>\n"
            "<meta name=viewport content='width=device-width,initial-scale=1'>\n<title>Сводка для врача</title>\n"
            f"<style>{STYLE}</style>\n</head>\n<body>\n" + "\n".join(body) + "\n</body>\n</html>\n")


def replace_lab(text: str, d: Data) -> str:
    """Меняет раздел сверки, остальное оставляет как есть. В старом отчёте раздела нет: ставит его перед границами файла."""
    new = "\n".join(lab_md(d)) + "\n"
    old = re.compile(rf"^## {LAB_TITLE}\n.*?(?=^## |\Z)", re.M | re.S)
    if old.search(text):
        return old.sub(lambda _: new, text, count=1)
    mark = "## Чего этот файл не показывает"
    return text.replace(mark, new + mark, 1) if mark in text else text.rstrip("\n") + "\n\n" + new


def main() -> int:
    ap = argparse.ArgumentParser(description="REPORT.md для человека и doctor.html для врача")
    ap.add_argument("--genetic", required=True, help="каталог с intake.json, screening.json и другими результатами")
    ap.add_argument("--drugs", help="каталог с pgx.json; по умолчанию тот же")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--consent-sensitive", action="store_true",
                    help="человек подтвердил, что хочет знать результаты по генам из списка SENSITIVE")
    ap.add_argument("--force", action="store_true", help="заменить готовый REPORT.md, даже если его правили")
    ap.add_argument("--update-lab", action="store_true",
                    help="в готовом REPORT.md заменить только раздел сверки с личным кабинетом; пояснения сохраняются")
    a = ap.parse_args()
    d = Data(a.genetic, a.drugs or a.genetic, a.consent_sensitive, a.out_dir)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    target = out / "REPORT.md"
    if target.exists() and not a.force and not a.update_lab:
        raise FileExistsError(f"{target} уже есть, в нём могут быть пояснения: удалите его или добавьте --force. "
                              "Если изменилась только сверка с личным кабинетом, добавьте --update-lab")
    today = datetime.date.today().isoformat()
    if a.update_lab and target.exists():
        target.write_text(replace_lab(target.read_text(encoding="utf-8"), d), encoding="utf-8")
    else:
        target.write_text(report_md(d, today), encoding="utf-8")
    (out / "doctor.html").write_text(doctor_html(d, today), encoding="utf-8")
    print(f"Записано: {target}, doctor.html")
    left = target.read_text(encoding="utf-8").count("[ПОЯСНИТЬ")
    if left:
        print(f"Осталось пояснений: {left}. Затем check_report.py")
    if d.missing:
        print("  ! Нет результатов: " + ", ".join(d.missing))
    if d.outdated:
        print("  ! Данные устарели: " + "; ".join(d.outdated))
    if d.lab_problem:
        print(f"  ! Сверка с личным кабинетом не сделана: {d.lab_problem}")
    elif d.lab is None:
        print(f"Выписки из личного кабинета нет ({out / 'lab.docx'}), сверка не делалась")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except OSError as err:
        sys.exit(f"ошибка: {err}")
