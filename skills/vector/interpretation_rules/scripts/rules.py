"""Правила: что означает запись ClinVar при данном генотипе. Чистые функции без ввода-вывода.

Правила описаны в ../SKILL.md; менять их надо в обоих местах, тесты — tests/test_rules.py.
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict

STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_multiple_submitters": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_classification": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
}

# Порядок разделов в отчёте
TIERS = {
    "matches": "Патогенный вариант, генотип подходит под тип наследования",
    "check": "Патогенный вариант, вывод требует уточнения",
    "carrier": "Носительство",
    "low_penetrance": "Низкая пенетрантность и аллели риска",
    "conflicting": "Лаборатории расходятся в оценке",
    "weak": "Оценка без критериев (0 звёзд)",
    "common": "Частые маркеры",
    "unchecked": "Частота не проверена, вывода нет",
}
COMMON_AF = 0.05  # порог BA1 из критериев ACMG/AMP

# Гены, о которых сначала спрашивают, хочет ли человек знать результат.
SENSITIVE = {
    "BRCA1", "BRCA2", "TP53", "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM",
    "APOE", "APP", "PSEN1", "PSEN2", "HTT", "PRNP",
}

RARE_AF = 1e-5
CHIP_RARE = ("Вариант крайне редкий (частота ниже 0,001 %): у чипов такие находки чаще ложные, "
             "чем верные (Weedon, BMJ 2021;372:n214).")
CHIP_UNKNOWN = ("Частота не проверена: посмотреть в gnomAD. Если она ниже 0,001 %, находка чипа "
                "чаще ложная, чем верная (Weedon, BMJ 2021;372:n214).")


def stars(revstat: str) -> int:
    """Звёзды ClinVar. Если статусов несколько, берётся худший."""
    return min((STARS.get(s, 0) for s in revstat.strip().split("|")), default=0)


def parse_significance(clnsig: str) -> dict:
    """CLNSIG в записи старых и новых выпусков ClinVar."""
    s = re.sub(r",_?low_penetrance", "~low", clnsig.lower())
    tokens = {t for t in re.split(r"[|/]|,_", s) if t}
    return {
        "pathogenic": bool(tokens & {"pathogenic", "likely_pathogenic"}),
        "low": bool(tokens & {"pathogenic~low", "likely_pathogenic~low", "established_risk_allele",
                              "likely_risk_allele", "risk_factor"}),
        "conflicting": any(t.startswith("conflicting_") for t in tokens),
    }


def parse_conflict(conf: str) -> dict[str, int]:
    """CLNSIGCONF: 'Pathogenic(2)|...', 'Pathogenic_(2)|...' или через запятую в старых выпусках."""
    return {m[0].strip(",_").replace("_", " "): int(m[1])
            for m in re.findall(r"([A-Za-z][A-Za-z_,]*?)\((\d+)\)", conf or "")}


def relevant(clnsig: str, conf: str) -> bool:
    """Нужна ли запись отчёту. Неопределённые и доброкачественные сюда не входят."""
    p = parse_significance(clnsig)
    if p["pathogenic"] or p["low"]:
        return True
    return p["conflicting"] and any("athogenic" in k or "risk" in k for k in parse_conflict(conf))


# ---------- тип наследования ----------

MOI_CODES = {
    "Autosomal recessive": "AR", "Autosomal dominant": "AD", "Semidominant": "AD",
    "X-linked": "XL", "X-linked recessive": "XL", "X-linked dominant": "XL",
    "Mitochondrial": "MT", "Y-linked inheritance": "YL",
}
VALID = {"Definitive", "Strong", "Moderate"}


class Inheritance:
    """Тип наследования из GenCC: сначала по паре ген–болезнь, затем по гену целиком."""

    def __init__(self, path=None):
        self.by_gene: dict[str, set] = defaultdict(set)
        self.by_pair: dict[tuple[str, str], set] = defaultdict(set)
        if path is None:
            return
        with open(path, encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            need = {"gene_symbol", "disease_curie", "classification_title", "moi_title"}
            if not need <= set(reader.fieldnames or ()):
                raise ValueError(f"{path}: нет колонок {sorted(need - set(reader.fieldnames or ()))}")
            for r in reader:
                code = MOI_CODES.get(r["moi_title"])
                if code and r["classification_title"] in VALID:
                    self.by_gene[r["gene_symbol"]].add(code)
                    self.by_pair[r["gene_symbol"], r["disease_curie"]].add(code)

    def lookup(self, gene: str, mondo: list[str]) -> tuple[set, str]:
        exact = set().union(*(self.by_pair.get((gene, m), set()) for m in mondo)) if mondo else set()
        if exact:
            return exact, "болезнь"
        return set(self.by_gene.get(gene, ())), "ген"


# ---------- вывод ----------

def zygosity(copies: int, n_alleles: int, chrom: str, sex: str) -> str:
    if chrom == "MT":
        return "мтДНК"
    if n_alleles == 1 or (chrom in ("X", "Y") and sex == "XY"):
        return "гемизигота"
    return "гомозигота" if copies == 2 else "гетерозигота"


def classify(*, clnsig: str, revstat: str, conf: str = "", chrom: str, copies: int, n_alleles: int,
             moi: set, moi_basis: str = "ген", af: float | None = None, sex: str = "undetermined",
             platform: str = "chip", other_hits: int = 0, frequency_unchecked: bool = False) -> dict:
    """Раздел отчёта, пояснения и то, что нужно подтвердить.

    other_hits — число других патогенных гетерозигот в том же гене.
    """
    sig = parse_significance(clnsig)
    n_stars = stars(revstat)
    zyg = zygosity(copies, n_alleles, chrom, sex)
    two_hits = copies == 2 or zyg == "гемизигота"
    why: list[str] = []

    if frequency_unchecked and af is None:
        return {"tier": "unchecked", "stars": n_stars, "zygosity": zyg,
                "why": ["Частота не проверена: база недоступна, вывода нет."], "confirm": []}

    if af is not None and af >= COMMON_AF and (n_stars < 2 or not sig["pathogenic"]):
        tier = "common"
        if af >= 0.99:
            why.append("Есть почти у всех людей: особенность эталонной сборки, а не мутация.")
        else:
            why.append("Есть у многих здоровых людей. Место таким маркерам в оценке частых болезней, "
                       "а не среди патогенных находок.")
    elif n_stars == 0:
        tier = "weak"
        why.append("Критерии оценки не приведены: сначала найти первичную публикацию.")
    elif sig["conflicting"]:
        tier = "conflicting"
        votes = parse_conflict(conf)
        if votes:
            why.append("Оценки лабораторий: " + ", ".join(f"{k} — {v}" for k, v in votes.items()) + ".")
        why.append("Рекомендации для бесспорно патогенных вариантов этого гена сюда не переносить.")
    elif sig["low"] and not sig["pathogenic"]:
        tier = "low_penetrance"
        why.append("Меняет вероятность, а не определяет болезнь. Решает семейная история.")
    else:
        tier, reason = _by_inheritance(moi, moi_basis, chrom, zyg, two_hits, sex, other_hits)
        why.append(reason)
        if moi and moi_basis == "ген" and tier != "check":
            why.append("Тип наследования взят по гену в целом: сверить с болезнью из ClinVar.")
        if sig["low"]:
            tier = "check" if tier == "matches" else tier
            why.append("Часть записей указывает низкую пенетрантность или фактор риска: вариант может "
                       "повышать вероятность болезни, а не вызывать её.")

    if af is not None and sig["pathogenic"] and not sig["conflicting"]:
        limit = 0.05 if moi == {"AR"} else 0.01
        if af >= limit:
            why.append(f"Частота {af:.1%} необычно высока для полностью пенетрантного варианта: "
                       "проверить пенетрантность и запись в ClinVar.")

    confirm = []
    if platform == "chip":
        confirm.append("Подтвердить клиническим методом (Сэнгер или NGS) до любых решений.")
        if af is None:
            confirm.append(CHIP_UNKNOWN)
        elif af < RARE_AF:
            confirm.append(CHIP_RARE)
    if chrom == "MT":
        confirm.append("Долю мутантной мтДНК (гетероплазмию) чип не измеряет.")
    return {"tier": tier, "stars": n_stars, "zygosity": zyg, "why": why, "confirm": confirm}


def _by_inheritance(moi, basis, chrom, zyg, two_hits, sex, other_hits) -> tuple[str, str]:
    if chrom == "MT":
        return "check", "Проявления мтДНК-вариантов зависят от доли мутантных копий."
    if not moi:
        return "check", "Тип наследования в GenCC не найден: по одному генотипу вывод не делать."
    if chrom in ("X", "Y") or moi & {"XL", "YL"}:
        if two_hits:
            return "matches", "Сцеплено с полом, нормальной копии нет."
        if sex == "XX":
            return "carrier", "Сцеплено с X, вторая копия обычная. У носительниц проявления возможны."
        return "check", "Сцеплено с X, а набор половых хромосом по файлу не определён."
    if moi == {"AR"}:
        if two_hits:
            return "matches", "Рецессивное наследование, вариант в обеих копиях."
        if other_hits:
            return "check", ("Рецессивное наследование, в гене есть ещё один патогенный вариант. Если они на "
                             "разных копиях, болезнь возможна. Фаза с чипа расчётная, нужен анализ родителей.")
        return "carrier", "Рецессивное наследование, вторая копия обычная. Важно при планировании детей."
    if "AR" in moi:
        return "check", (f"В GenCC для этой записи ({basis}) есть и доминантные, и рецессивные формы: "
                         "решает, о какой болезни идёт речь.")
    return "matches", "Доминантное наследование, достаточно одной копии. Пенетрантность бывает неполной."
