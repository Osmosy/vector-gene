# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Фармакогенетика по таблицам PharmCAT. Сеть не нужна.

  uv run pgx.py call --genotypes …/genotypes.tsv.gz --out-dir …   # разбор здесь же
  uv run pgx.py vcf  --genotypes …/genotypes.tsv.gz --out-dir …   # VCF для самого PharmCAT

Диплотип выбирается по правилам PharmCAT NamedAlleleMatcher для данных без фазы:
непрочитанные позиции исключаются, пустая ячейка таблицы означает эталон, побеждает
наибольший балл. Сверх того отчёт показывает, какие аллели файл проверить не смог.
Доз здесь нет: их дают CPIC, DPWG и врач.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from itertools import combinations_with_replacement
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "_lib"))
import vgkit as vg  # noqa: E402

CACHE = Path(os.environ.get("VECTOR_GENE_CACHE", Path.home() / ".cache" / "vector-gene"))
RESOURCES = "src/main/resources/org/pharmgkb/pharmcat"
IUPAC = {"R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
         "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
# Диплотип этих генов по набору SNP не называется: перечисляются только найденные варианты.
LISTED = {
    "DPYD": "фенотип задают два аллеля с наименьшей функцией, для этого нужна фаза",
    "RYR1": "значение имеет каждый отдельный вариант, а не пара",
    "CFTR": "таблица создана для подбора ивакафтора, а не для поиска носительства",
    "G6PD": "результат зависит от числа X-хромосом",
}
SKIPPED = {"CYP2D6"}  # нужны число копий и структурные варианты
NORMAL = {"Normal Metabolizer", "Normal Function", "Normal", "Uncertain Susceptibility"}
FUNCTION_OK = {"Normal function", "Increased function", "1.0", "ivacaftor responsive"}
PHENOTYPE_RU = {
    "Normal Metabolizer": "нормальный метаболизатор", "Intermediate Metabolizer": "промежуточный метаболизатор",
    "Poor Metabolizer": "медленный метаболизатор", "Rapid Metabolizer": "быстрый метаболизатор",
    "Ultrarapid Metabolizer": "сверхбыстрый метаболизатор",
    "Likely Intermediate Metabolizer": "вероятно промежуточный метаболизатор",
    "Likely Poor Metabolizer": "вероятно медленный метаболизатор",
    "Possible Intermediate Metabolizer": "возможно промежуточный метаболизатор",
    "Normal Function": "нормальная функция", "Decreased Function": "сниженная функция",
    "Poor Function": "низкая функция", "Increased Function": "повышенная функция",
    "Possible Decreased Function": "возможно сниженная функция", "Indeterminate": "функция неизвестна",
    "Uncertain Susceptibility": "известных вариантов риска не прочитано",
    "Malignant Hyperthermia Susceptibility": "риск злокачественной гипертермии",
}


# ---------- таблицы PharmCAT ----------

class Tables:
    def __init__(self, root: Path):
        base = root / RESOURCES
        files = sorted((base / "definition/alleles").glob("*_translation.json"))
        if not files:
            raise vg.InputError(f"нет таблиц PharmCAT в {root}: сначала fetch_refs.py pharmcat")
        self.genes, self.phenotypes = {}, {}
        for path in files:
            j = json.loads(path.read_text(encoding="utf-8"))
            if not j.get("genomeBuild", "GRCh38").startswith("GRCh38"):
                raise vg.InputError(f"{path.name}: сборка {j['genomeBuild']}, нужна GRCh38")
            self.genes[j["gene"]] = j
        self.version = next(iter(self.genes.values()))["version"]
        self.exemptions = json.loads((base / "definition/alleles/exemptions.json").read_text(encoding="utf-8"))
        for path in (base / "phenotype").glob("*.json"):
            j = json.loads(path.read_text(encoding="utf-8"))
            self.phenotypes[j["gene"]] = j
        guidance = base / "reporter/prescribing_guidance.json"
        self.guidelines = (json.loads(guidance.read_text(encoding="utf-8"))["guidelines"]
                           if guidance.is_file() else [])


def index_genotypes(path) -> tuple[dict, dict]:
    meta, rows = vg.read_table(path)
    by_pos: dict[tuple[str, int], list] = {}
    for g in rows:
        if g.pos38:
            by_pos.setdefault((g.chrom38, g.pos38), []).append(g)
    return meta, by_pos


def observed(chrom: str, pos: int, ref: str, alts: list[str], by_pos: dict) -> tuple[str, list[str]]:
    """Что файл говорит о позиции: ('ok', два аллеля), 'nocall' или 'absent'."""
    seen = "absent"
    for g in by_pos.get((vg.norm_chrom(chrom), pos), ()):
        results = [(alt, *vg.compare(g, *vg.trim(pos, ref, alt))) for alt in alts]
        states = {s for _, s, _ in results}
        if states & {"variant", "reference", "reference_alt_differs"}:
            n = max(1, len(g.alleles))
            alleles = [alt for alt, s, copies in results if s == "variant" for _ in range(copies)]
            rest = n - len(alleles)
            if rest and "other_allele" in states and not states & {"reference", "reference_alt_differs"}:
                # Вторым стоит аллель, которого нет в таблице, либо обычный эталон.
                others = [a for a in g.alleles if a not in alleles]
                if any(a != g.ref for a in others) and g.ref:
                    seen = "nocall"
                    continue
            alleles += [ref] * rest
            return "ok", sorted(alleles, key=lambda a: a != ref)
        if states & {"nocall", "other_allele"}:
            seen = "nocall"
    return seen, []


# ---------- выбор диплотипа ----------

def natural(name: str) -> list:
    """*2 раньше *17, эталон раньше остальных."""
    return [0 if "reference" in name.lower() else 1,
            *(int(x) if x.isdigit() else -1 for x in re.split(r"(\d+)", name)), name]


def pair_name(pair: tuple[str, str]) -> str:
    return "/".join(sorted(pair, key=natural))


def suballele_map(j: dict) -> dict[str, str]:
    """Субаллель → основной аллель, под которым записана функция (*45.002 → *45)."""
    return {sub: core for sub, core in (j.get("suballelesMap") or {}).items() if isinstance(core, str)}


def is_wobble(cell: str | None) -> bool:
    return cell in IUPAC


def fits(cell: str, allele: str) -> bool:
    return cell == allele or allele in IUPAC.get(cell, "")


def prepare(j: dict, exemption: dict, known: list[int]) -> tuple[list[dict], list[str]]:
    """Аллели, приведённые к прочитанным позициям. Второе — аллели, которые проверить нечем."""
    variants, named = j["variants"], j["namedAlleles"]
    reference = next(n for n in named if n.get("reference"))
    ignored = set(exemption.get("ignoredAlleles", ()))
    ready, untested = [], []
    for n in named:
        if n.get("structuralVariant") or n["name"] in ignored:
            continue
        defining = [i for i, c in enumerate(n["alleles"]) if c is not None]
        score = sum(i in known for i in defining) - n.get("numPartials", 0)
        if score <= 0:
            untested.append(n["name"])
            continue
        cells = {}
        for i in known:
            cell = n["alleles"][i]
            if cell is None:
                cell = reference["alleles"][i]
                cell = variants[i]["ref"] if is_wobble(cell) else cell
                cells[i] = (cell, False)
            else:
                cells[i] = (cell, is_wobble(cell))
        ready.append({"name": n["name"], "score": score, "cells": cells,
                      "missing": [i for i in defining if i not in known]})
    return ready, untested


def pair_score(a: dict, b: dict, state: dict[int, list[str]], refs: dict[int, str]) -> int | None:
    """Балл пары или None, если она не объясняет генотип. Фаза неизвестна, поэтому позиции независимы."""
    total = a["score"] + b["score"]
    for i, alleles in state.items():
        (ca, wa), (cb, wb) = a["cells"][i], b["cells"][i]
        x, y = alleles[0], alleles[-1]
        best = None
        for p, q in {(x, y), (y, x)}:
            if fits(ca, p) and fits(cb, q):
                # Неоднозначный код не даёт балла там, где стоит эталон.
                penalty = (wa and p == refs[i]) + (wb and q == refs[i])
                best = penalty if best is None else min(best, penalty)
        if best is None:
            return None
        total -= best
    return total


def split_state(gene: str, tables: Tables, by_pos: dict) -> tuple[dict, dict]:
    ignored = {p["position"] for p in tables.exemptions.get(gene, {}).get("ignoredPositions", ())}
    known, unread = {}, {}
    for i, v in enumerate(tables.genes[gene]["variants"]):
        if v["position"] in ignored:
            continue
        status, alleles = observed(v["chromosome"], v["position"], v["ref"], v["alts"], by_pos)
        if status == "ok":
            known[i] = alleles
        else:
            unread[i] = status
    return known, unread


def unresolved_tier1(j: dict, exemption: dict, functions: dict, known: dict, label) -> list[dict]:
    """Аллели из обязательного минимума AMP (Tier 1), которые файл не смог ни найти, ни исключить."""
    out = []
    for n in j["namedAlleles"]:
        if n["name"] not in exemption.get("amp1Alleles", ()) or n.get("reference"):
            continue
        marks = []
        for i, cell in enumerate(n["alleles"]):
            shared = any(m["alleles"][i] == cell and functions.get(m["name"]) in ("Normal function", "1.0")
                         for m in j["namedAlleles"] if m["name"] != n["name"])
            if cell is not None and not is_wobble(cell) and cell != j["variants"][i]["ref"] and not shared:
                marks.append((i, cell))
        excluded = any(i in known and cell not in known[i] for i, cell in marks)
        unread = [label(i) for i, _ in marks if i not in known]
        if unread and not excluded:
            out.append({"allele": n["name"], "positions": unread})
    return out


def call_gene(gene: str, tables: Tables, known: dict, unread: dict) -> dict:
    j, exemption = tables.genes[gene], tables.exemptions.get(gene, {})
    variants = j["variants"]
    label = lambda i: variants[i]["rsid"] or variants[i]["chromosomeHgvsName"]  # noqa: E731
    functions = tables.phenotypes.get(gene, {}).get("haplotypes", {})
    r = {
        "gene": gene, "positions": len(known) + len(unread), "called": len(known),
        "nocall": sum(s == "nocall" for s in unread.values()),
        "absent": sum(s == "absent" for s in unread.values()),
        "nonreference": [{"position": label(i), "alleles": "/".join(a)} for i, a in known.items()
                         if any(x != variants[i]["ref"] for x in a)],
        "diplotypes": [], "alternatives": [], "phenotypes": [], "note": "",
        "tier1_missing": [], "untested": [], "drugs": [], "found": [], "provisional": False,
    }
    r["tier1_missing"] = unresolved_tier1(j, exemption, functions, known, label)
    if not known:
        r["note"] = "ни одна позиция не прочитана"
        return r

    ready, untested = prepare(j, exemption, list(known))
    r["untested"] = [{"allele": a, "function": functions[a]} for a in untested
                     if a in functions and functions[a] not in FUNCTION_OK
                     and "ncertain" not in functions[a] and "nknown" not in functions[a]]
    if gene in LISTED:
        found = []
        for n in j["namedAlleles"]:
            if n.get("reference"):
                continue
            marks = [i for i, c in enumerate(n["alleles"])
                     if c is not None and not is_wobble(c) and c != variants[i]["ref"]]
            if marks and all(i in known and n["alleles"][i] in known[i] for i in marks):
                found.append({"allele": n["name"], "function": functions.get(n["name"], "нет данных"),
                              "copies": min(known[i].count(n["alleles"][i]) for i in marks)})
        r.update(found=found, note=LISTED[gene])
        return r

    required = [i for i in unread if variants[i]["position"] in exemption.get("requiredPositions", ())]
    if required:
        r["note"] = "не прочитаны обязательные позиции: " + ", ".join(label(i) for i in required)
        return r
    refs = {i: variants[i]["ref"] for i in known}
    homs = [i for i, a in known.items() if a[0] == a[-1]]
    ready = [h for h in ready if all(fits(h["cells"][i][0], known[i][0]) for i in homs)]
    scored = {}
    for a, b in combinations_with_replacement(ready, 2):
        s = pair_score(a, b, known, refs)
        if s is not None:
            scored[a["name"], b["name"]] = s
    if not scored:
        r["note"] = "набор прочитанных аллелей не совпал ни с одним известным диплотипом"
        return r
    best = max(scored.values())
    top = [k for k, s in scored.items() if s == best]
    names = {pair_name(k) for k in scored}
    for rule in exemption.get("unphasedDiplotypePriorities", ()) if len(known) - len(homs) > 1 else ():
        if rule["pick"] in names and set(rule["list"]) <= names:
            top = [k for k in scored if pair_name(k) == rule["pick"]]
            r["note"] = "из равноправных вариантов выбран более частый (правило PharmCAT)"
            break
    core = suballele_map(j)
    rest = sorted((k for k in scored if k not in top), key=lambda k: (-scored[k], natural(pair_name(k))))
    top, rest = ([tuple(core.get(x, x) for x in k) for k in group] for group in (top, rest))
    r["diplotypes"] = sorted({pair_name(k) for k in top}, key=natural)
    r["alternatives"] = [n for n in dict.fromkeys(map(pair_name, rest)) if n not in r["diplotypes"]]
    table = {frozenset(d["diplotypekey"].items()): d for d in tables.phenotypes.get(gene, {}).get("diplotypes", ())}
    hits = []
    for a, b in top:
        key = frozenset({a: 2}.items() if a == b else {a: 1, b: 1}.items())
        if key in table:
            hits.append(table[key])
    r["phenotypes"] = sorted({h["generesult"] for h in hits})
    if hits and len(r["phenotypes"]) == 1 and len(hits) == len(top) and r["phenotypes"][0] not in NORMAL:
        lookup = [hits[0]["generesult"], hits[0]["lookupkey"], *(h["diplotypekey"] for h in hits)]
        r["drugs"] = drugs_for(gene, lookup, tables.guidelines)
    # «Норму» нельзя обещать, пока не проверены аллели из минимума AMP, а там, где такого
    # списка нет, — пока есть любые непроверенные аллели с изменённой функцией.
    normal = set(r["phenotypes"]) <= NORMAL
    r["provisional"] = bool(r["tier1_missing"] or (normal and r["untested"] and not exemption.get("amp1Alleles")))
    return r


def drugs_for(gene: str, lookup: list, guidelines: list[dict]) -> list[dict]:
    """Препараты, для которых CPIC или DPWG меняют назначение при таком фенотипе. Без доз."""
    out = {}
    for item in guidelines:
        g = item["guideline"]
        if g["source"] not in ("CPIC", "DPWG"):
            continue
        for rec in item["recommendations"]:
            if not (rec.get("dosingInformation") or rec.get("alternateDrugAvailable")):
                continue
            for key in rec.get("lookupKey") or ():
                if key.get(gene) in lookup:
                    partners = sorted(set(key) - {gene})
                    for c in rec.get("relatedChemicals") or g["relatedChemicals"]:
                        d = out.setdefault((c["name"], g["source"]), {
                            "drug": c["name"], "source": g["source"], "guideline": g["id"], "with": partners})
                        d["with"] = sorted(set(d["with"]) & set(partners))
    return sorted(out.values(), key=lambda d: (d["drug"], d["source"]))


def drug_genes(guidelines: list[dict]) -> dict[str, list[str]]:
    """Все препараты с рекомендациями CPIC или DPWG и гены, от которых они зависят."""
    out: dict[str, set[str]] = {}
    for item in guidelines:
        g = item["guideline"]
        if g["source"] not in ("CPIC", "DPWG"):
            continue
        genes = {x["symbol"] for x in g.get("relatedGenes") or ()}
        drugs = {c["name"] for c in g["relatedChemicals"]}
        for rec in item["recommendations"]:
            genes |= {k for key in rec.get("lookupKey") or () for k in key}
            drugs |= {c["name"] for c in rec.get("relatedChemicals") or ()}
        for name in drugs:
            out.setdefault(name, set()).update(genes)
    return {k: sorted(v) for k, v in sorted(out.items())}


# ---------- отчёт ----------

def phenotype_text(r: dict) -> str:
    if not r["phenotypes"]:
        return "—"
    text = " или ".join(PHENOTYPE_RU.get(p, p) for p in r["phenotypes"])
    if r["provisional"]:
        text += (" (только по прочитанным позициям)" if set(r["phenotypes"]) <= NORMAL else " (предварительно)")
    return text


def diplotype_text(r: dict, limit: int = 3) -> str:
    if r["gene"] in LISTED:
        return "не называется" if r["called"] else "не определён"
    if not r["diplotypes"]:
        return "не определён"
    shown = [re.sub(r"^(rs\d+ )(.*)/\1", r"\1\2/", d) for d in r["diplotypes"][:limit]]
    text = " или ".join(shown)
    return text + (f" и ещё {len(r['diplotypes']) - limit}" if len(r["diplotypes"]) > limit else "")


def to_markdown(results: list[dict], meta: dict, version: str) -> str:
    out = ["# pgx — фармакогенетика по таблицам PharmCAT", "",
           "> Результат навыка `pharmacogenomics`. Не назначение: менять лечение самостоятельно нельзя.",
           "> Следствия записываются в `HYPOTHESES.md` с пометкой «требует проверки врачом».", "",
           f"- Таблицы PharmCAT: {version}", f"- Файл: {meta.get('source')}, {meta.get('platform')}",
           "- Непрочитанная позиция считается неизвестной, а не эталоном. Фаза не используется.", ""]
    actionable = [r for r in results if r["drugs"]]
    if actionable:
        out += ["## Показать врачу", ""]
        for r in actionable:
            out += [f"### {r['gene']} {diplotype_text(r)} — {phenotype_text(r)}", "",
                    "Рекомендации CPIC или DPWG меняют назначение для препаратов:", ""]
            for d in r["drugs"]:
                partner = f", вместе с {', '.join(d['with'])}" if d["with"] else ""
                out.append(f"- {d['drug']} ({d['source']}{partner}): "
                           f"<https://www.clinpgx.org/guidelineAnnotation/{d['guideline']}>")
            out.append("")
    out += ["## Все гены", "", "| Ген | Диплотип | Фенотип | Прочитано |", "|---|---|---|---|"]
    out += [f"| {r['gene']} | {diplotype_text(r)} | {phenotype_text(r)} | {r['called']} из {r['positions']} |"
            for r in results]
    gaps = [r for r in results if r["tier1_missing"]]
    if gaps:
        out += ["", "## Не проверены важные аллели", "",
                "Эти аллели входят в обязательный минимум AMP (Tier 1). Файл не смог их ни найти, ни "
                "исключить, поэтому вывод по таким генам предварительный.", ""]
        out += [f"- **{r['gene']}:** " + "; ".join(f"{t['allele']} ({', '.join(t['positions'])})"
                                                    for t in r["tier1_missing"]) for r in gaps]
    out += ["", "## Подробно", ""]
    for r in results:
        out += [f"### {r['gene']}", "",
                f"- Прочитано {r['called']} из {r['positions']}; не прочитано {r['nocall']}, нет в файле {r['absent']}",
                "- Отличия от эталона: " + (", ".join(f"{v['position']} {v['alleles']}" for v in r["nonreference"])
                                            or "нет")]
        if r["note"]:
            out.append(f"- Замечание: {r['note']}")
        if r["gene"] in LISTED:
            out.append("- Найденные аллели: " + ("; ".join(
                f"{f['allele']}, копий {f['copies']}, функция {f['function']}" for f in r["found"]) or "нет"))
        if len(r["diplotypes"]) > 1:
            out.append("- Равноправные варианты: " + ", ".join(r["diplotypes"][:12])
                       + (" и другие" if len(r["diplotypes"]) > 12 else ""))
        if r["alternatives"]:
            out.append("- Менее вероятные: " + ", ".join(r["alternatives"][:6])
                       + (f" и ещё {len(r['alternatives']) - 6}" if len(r["alternatives"]) > 6 else ""))
        if r["untested"]:
            out.append(f"- Аллелей с изменённой функцией, которые файл не проверяет: {len(r['untested'])} ("
                       + ", ".join(u["allele"] for u in r["untested"][:10])
                       + (", …" if len(r["untested"]) > 10 else "") + ")")
        out.append("")
    out += ["## Чего здесь нет", "",
            "- **CYP2D6:** нужны число копий и структурные варианты.",
            "- **HLA-A, HLA-B, MT-RNR1:** PharmCAT не определяет их по VCF, нужен отдельный тест.",
            "- **Доз и замен:** они в рекомендациях по ссылкам и у врача."]
    return "\n".join(out) + "\n"


# ---------- команды ----------

def cmd_vcf(a, tables, meta, by_pos) -> int:
    """VCF по списку pharmcat_positions.vcf: все позиции, непрочитанные как ./."""
    src = Path(a.pharmcat) / "pharmcat_positions.vcf"
    if not src.is_file():
        raise vg.InputError(f"нет {src}")
    out = Path(a.out_dir) / "pharmcat_ready.vcf"
    out.parent.mkdir(parents=True, exist_ok=True)
    done = total = 0
    with vg.open_text(src) as fh, out.open("w", encoding="utf-8", newline="\n") as w:
        for line in fh:
            if line.startswith("##"):
                w.write(line)
                continue
            f = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM"):
                w.write("\t".join([*f[:9], "SAMPLE"]) + "\n")
                continue
            alts = f[4].split(",")
            status, alleles = observed(f[0], int(f[1]), f[3], alts, by_pos)
            pool = [f[3], *alts]
            gt = "/".join(str(pool.index(x)) for x in alleles) if status == "ok" else "./."
            if len(alleles) == 1 and vg.norm_chrom(f[0]) in vg.AUTOSOMES:
                gt = f"{gt}/{gt}"
            total += 1
            done += status == "ok"
            w.write("\t".join([*f[:8], "GT", gt]) + "\n")
    print(f"{out}: прочитано {done} из {total} позиций PharmCAT")
    print("Препроцессору PharmCAT ключ --missing-to-ref не передавать: пропуски чипа не эталон.")
    return 0


def cmd_call(a, tables, meta, by_pos) -> int:
    results = []
    for gene in tables.genes:
        if gene not in SKIPPED:
            results.append(call_gene(gene, tables, *split_state(gene, tables, by_pos)))
    if not any(r["called"] for r in results):
        raise vg.InputError("ни одной позиции PharmCAT в файле не прочитано: проверьте intake.md")
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "pgx.json").write_text(json.dumps(
        {"pharmcat_tables": tables.version, "sample": meta, "genes": results,
         "drug_genes": drug_genes(tables.guidelines)},
        ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "pgx.md").write_text(to_markdown(results, meta, tables.version), encoding="utf-8")
    for r in results:
        print(f"{r['gene']:8} {diplotype_text(r):40} {phenotype_text(r)}")
    print(f"Записано: {out}/pgx.md, pgx.json")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Фармакогенетика по таблицам PharmCAT")
    ap.add_argument("command", choices=("call", "vcf"))
    ap.add_argument("--genotypes", required=True, help="genotypes.tsv.gz из genotype_intake")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--pharmcat", default=CACHE / "PharmCAT", help="каталог PharmCAT из fetch_refs.py")
    a = ap.parse_args()
    tables = Tables(Path(a.pharmcat))
    meta, by_pos = index_genotypes(a.genotypes)
    return (cmd_vcf if a.command == "vcf" else cmd_call)(a, tables, meta, by_pos)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except vg.InputError as e:
        sys.exit(f"ошибка: {e}")
