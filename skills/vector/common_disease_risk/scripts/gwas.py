# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Частые болезни по каталогу GWAS: какие аллели риска есть, сколько их и каков эффект. Сеть не нужна.

  uv run gwas.py --genotypes data/patient/genetic/genotypes.tsv.gz --out-dir data/patient/genetic

Каталог скачивает fetch_refs.py gwas. Создаёт gwas.md и gwas.json. Это описание, а не прогноз:
общий риск считает pgs.py, и только если данных достаточно.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve()
for sub in ("_lib", "local_screening/scripts"):
    sys.path.insert(0, str(HERE.parents[2] / sub))
import vgkit as vg  # noqa: E402
from screen import CACHE  # noqa: E402

REFERENCES = HERE.parents[1] / "references"
P_MAX = 5e-8            # общепринятый порог значимости для всего генома
WINDOW = 500_000        # сигналы ближе 500 тыс. нуклеотидов считаются одним локусом
OR_MAX = 20             # большие значения в каталоге — почти всегда ошибка записи
SHOWN = 5
COMMON = 0.8            # аллель риска, который есть почти у всех, в примеры не выносится
APOE = {"rs429358", "rs7412"}    # выдают ε4: о риске болезни Альцгеймера спрашивают отдельно
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


# ---------- направление эффекта ----------

def allele_copies(named: str, alleles: list[str], ref: str, reported: set = frozenset()) -> tuple[int | None, str]:
    """Сколько копий названного в каталоге аллеля у человека, или почему сказать нельзя.

    Каталог не гарантирует, что аллель записан по прямой цепи. Если в точке видны два аллеля,
    цепь определяется по ним. Если только один, второй неизвестен: у чипов ALT в строках 0/0
    условный. Тогда помогает лишь то, что называли для этой точки другие работы (reported).
    """
    if named not in COMP or any(len(a) != 1 for a in alleles) or len(ref) > 1:
        return None, "не одиночная замена"
    seen = set(alleles) | ({ref} if ref else set())
    if len(seen) > 2:
        return None, "в точке больше двух аллелей"
    if len(seen) == 2:
        if {COMP[a] for a in seen} == seen:
            return None, "замена A/T или C/G: цепь не определить"
        if named in seen:
            return alleles.count(named), ""
        if COMP[named] in seen:
            return alleles.count(COMP[named]), ""
        return None, "аллели файла и каталога не совпали"
    only = next(iter(seen))
    if COMP[named] == only or COMP[only] in reported:
        return None, "прочитан один аллель, цепь не определить"
    return (len(alleles) if named == only else 0), ""


# ---------- каталог ----------

def open_catalog(path):
    path = Path(path)
    if path.suffix == ".zip":
        z = zipfile.ZipFile(path)
        for name in sorted(n for n in z.namelist() if n.endswith(".tsv")):
            with z.open(name) as raw:
                yield from csv.DictReader(io.TextIOWrapper(raw, "utf-8", errors="replace"),
                                          delimiter="\t", quoting=csv.QUOTE_NONE)
    else:
        with vg.open_text(path) as fh:
            yield from csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)


NEED = {"MAPPED_TRAIT_URI", "STRONGEST SNP-RISK ALLELE", "CHR_ID", "CHR_POS", "P-VALUE", "OR or BETA",
        "95% CI (TEXT)", "RISK ALLELE FREQUENCY", "INITIAL SAMPLE SIZE", "PUBMEDID", "MAPPED_GENE"}


def number(text: str) -> float | None:
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def load_signals(path, traits: dict, ancestry: str) -> dict[str, list[dict]]:
    """Сигналы по признакам: одна точка, один признак и названный аллель.

    Крупные работы дают вместо отношения шансов бету («unit increase»). Направление из неё берём,
    а величину нет: масштаб беты зависит от модели.
    """
    out, votes, checked = defaultdict(list), Counter(), False
    for r in open_catalog(path):
        if not checked:
            if not NEED <= set(r):
                raise vg.InputError(f"{path}: нет колонок {sorted(NEED - set(r))}")
            checked = True
        uris = {u.rsplit("/", 1)[-1] for u in re.split(r",\s*", r["MAPPED_TRAIT_URI"] or "")}
        if len(uris) != 1 or not uris & traits.keys():
            continue
        m = re.fullmatch(r"(rs\d+)-([ACGT])", (r["STRONGEST SNP-RISK ALLELE"] or "").strip())
        if m and (r["CHR_POS"] or "").isdigit():
            votes[vg.build_vote(m[1], vg.norm_chrom(r["CHR_ID"]), int(r["CHR_POS"]))] += 1
        p, value = number(r["P-VALUE"]), number(r["OR or BETA"])
        if not m or m[1] in APOE or p is None or p > P_MAX or not value or not (r["CHR_POS"] or "").isdigit():
            continue
        text = (r["95% CI (TEXT)"] or "").lower()
        if re.search(r"unit|increase|decrease", text):
            odds, protective = None, "decrease" in text
        elif 1 / OR_MAX <= value <= OR_MAX:
            odds, protective = value, value < 1
        else:
            continue
        if ancestry and ancestry.lower() not in (r["INITIAL SAMPLE SIZE"] or "").lower():
            continue
        out[uris.pop()].append({
            "rsid": m[1], "allele": m[2], "chrom": vg.norm_chrom(r["CHR_ID"]), "pos": int(r["CHR_POS"]),
            "p": p, "or": odds, "protective": protective, "raf": number(r["RISK ALLELE FREQUENCY"]),
            "gene": (r["MAPPED_GENE"] or "").strip(), "pmid": r["PUBMEDID"]})
    if votes["GRCh37"] > votes["GRCh38"]:
        raise vg.InputError(f"{path}: координаты в GRCh37, нужен выпуск каталога в GRCh38")
    return out


def loci(signals: list[dict]) -> list[list[dict]]:
    """Сигналы, сгруппированные вокруг самых значимых."""
    groups: list[list[dict]] = []
    for s in sorted(signals, key=lambda s: (s["p"], s["rsid"])):
        home = next((g for g in groups if g[0]["chrom"] == s["chrom"] and abs(g[0]["pos"] - s["pos"]) < WINDOW), None)
        if home is None:
            groups.append([s])
        else:
            home.append(s)
    return groups


def summarize(signals: list[dict], by_pos: dict) -> dict:
    """Один показатель на локус: самый значимый сигнал, который файл прочитал и у которого ясно направление."""
    read, unclear, groups = [], 0, loci(signals)
    reported = defaultdict(set)
    for s in signals:
        reported[s["chrom"], s["pos"]].add(s["allele"])
    for g in groups:
        reason = None
        for s in g:
            geno = by_pos.get((s["chrom"], s["pos"]))
            if geno is None:
                continue
            copies, why = allele_copies(s["allele"], geno.alleles, geno.ref, reported[s["chrom"], s["pos"]])
            if copies is None:
                reason = reason or why
                continue
            n = len(geno.alleles)
            # Отношение шансов меньше 1 описывает защитный аллель. Считаем всегда аллель риска, то есть другой.
            flip = s["protective"]
            odds = s["or"] or next((x["or"] for x in g if x["rsid"] == s["rsid"] and x["allele"] == s["allele"]
                                    and x["or"] and x["protective"] == flip), None)
            read.append({**s, "genotype": "/".join(geno.alleles), "n": n, "lead": s is g[0],
                         "copies": n - copies if flip else copies,
                         "risk_allele": f"не {s['allele']}" if flip else s["allele"],
                         "or": round(1 / odds if flip else odds, 3) if odds else None,
                         "raf": round(1 - s["raf"] if flip else s["raf"], 4) if s["raf"] is not None else None})
            break
        else:
            unclear += reason is not None
    read.sort(key=lambda s: (s["copies"] == 0, -(s["or"] or 1)))
    with_raf = [s for s in read if s["raf"] and 0 < s["raf"] < 1]
    return {"loci": len(groups), "read": len(read), "unclear": unclear,
            "risk_copies": sum(s["copies"] for s in read), "risk_max": sum(s["n"] for s in read),
            "max_with_raf": sum(s["n"] for s in with_raf),
            "copies_with_raf": sum(s["copies"] for s in with_raf),
            "expected": round(sum(s["n"] * s["raf"] for s in with_raf), 1) if with_raf else None,
            "signals": read}


# ---------- отчёт ----------

def to_markdown(meta: dict, results: list[dict], ancestry: str) -> str:
    out = ["# gwas — частые болезни, отдельные маркеры", "",
           "> Результат навыка `common_disease_risk`. Это не прогноз и не диагноз: каждый маркер меняет шансы",
           "> на проценты, а семейная история, давление, вес и курение значат больше.", "",
           f"- Файл: {meta.get('source')}, {meta.get('platform')}",
           f"- Каталог GWAS: p ≤ 5·10⁻⁸, выборки: {ancestry or 'любые'}; один маркер на участок в 500 тыс. нуклеотидов",
           "- «Аллелей риска» — сколько их у человека из возможных. «В среднем» — сколько ожидается по частотам из тех же "
           "работ. Близкие числа значат обычный риск.", "",
           "| Болезнь | Участков известно | Прочитано | Аллелей риска | В среднем |", "|---|---|---|---|---|"]
    for r in results:
        have = f"{r['copies_with_raf']} из {r['max_with_raf']}" if r["max_with_raf"] else "—"
        out.append(f"| {r['name']} | {r['loci']} | {r['read']} | {have} | "
                   f"{'—' if r['expected'] is None else r['expected']} |")
    for r in results:
        top = [s for s in r["signals"] if s["copies"] and s["or"] and s["raf"] and s["raf"] <= COMMON][:SHOWN]
        if not top:
            continue
        out += ["", f"## {r['name']}", "", "| Маркер | Ген рядом | Генотип | Аллель риска | Копий | Его частота | Отношение шансов | PMID |",
                "|---|---|---|---|---|---|---|---|"]
        out += [f"| {s['rsid']} | {s['gene'] or '—'} | {s['genotype']} | {s['risk_allele']} | {s['copies']} | "
                f"{'—' if s['raf'] is None else format(s['raf'], '.0%')} | {s['or']:.2f} | {s['pmid']} |" for s in top]
    out += ["", "## Как это читать", "",
            "- Примеры — самые сильные из имеющихся маркеров, поэтому они у всех выглядят тревожно.",
            "- Счёт аллелей идёт только по маркерам, для которых работа указала частоту.",
            f"- Аллели риска, которые встречаются чаще {COMMON:.0%}, в примеры не вынесены.",
            "- Генотип без аллеля риска в таблицу не попадает и риском не называется.",
            "- Точки A/T и C/G пропущены, когда это видно по данным: по ним не понять, на какой цепи записан риск."]
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Маркеры частых болезней из каталога GWAS")
    ap.add_argument("--genotypes", required=True, help="genotypes.tsv.gz из genotype_intake")
    ap.add_argument("--catalog", default=CACHE / "gwas-associations.zip", help="все ассоциации, .zip или .tsv")
    ap.add_argument("--traits", default=REFERENCES / "traits.tsv")
    ap.add_argument("--ancestry", default="European", help="слово из описания выборки; пусто — любые")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    if not Path(a.catalog).is_file():
        raise vg.InputError(f"нет {a.catalog}: сначала fetch_refs.py gwas")
    with open(a.traits, encoding="utf-8", newline="") as fh:
        traits = {r["trait_id"]: r for r in csv.DictReader((x for x in fh if x[0] != "#"), delimiter="\t")}
    signals = load_signals(a.catalog, traits, a.ancestry)
    if not signals:
        raise vg.InputError("в каталоге нет подходящих сигналов: проверьте --catalog и --ancestry")
    places = {(s["chrom"], s["pos"]) for group in signals.values() for s in group}
    meta, rows = vg.read_table(a.genotypes)
    by_pos = {}
    for g in rows:
        if (g.chrom38, g.pos38) in places and g.state == "ok" and len(g.ref) <= 1:
            by_pos.setdefault((g.chrom38, g.pos38), g)
    results = [{"trait_id": t, "name": info["name"], "area": info["area"], **summarize(signals[t], by_pos)}
               for t, info in traits.items() if signals.get(t)]

    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "gwas.json").write_text(json.dumps({"sample": meta, "ancestry": a.ancestry, "traits": results},
                                              ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "gwas.md").write_text(to_markdown(meta, results, a.ancestry), encoding="utf-8")
    for r in results:
        print(f"{r['name']}: участков {r['loci']}, прочитано {r['read']}, аллелей риска {r['risk_copies']} из {r['risk_max']}")
    print(f"Записано: {out}/gwas.md, gwas.json")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, zipfile.BadZipFile) as e:
        sys.exit(f"ошибка: {e}")
