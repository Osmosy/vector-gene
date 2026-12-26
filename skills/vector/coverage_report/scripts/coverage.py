# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Что файл проверил, а что нет: гены ACMG SF и варианты, частые в России. Сеть не нужна.

  uv run coverage.py --genotypes data/patient/genetic/genotypes.tsv.gz --out-dir data/patient/genetic

Создаёт coverage.md и coverage.json. Оба списка лежат в references/, их можно заменить своими.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve()
for sub in ("_lib", "interpretation_rules/scripts", "local_screening/scripts"):
    sys.path.insert(0, str(HERE.parents[2] / sub))
import rules  # noqa: E402
import screen  # noqa: E402
import vgkit as vg  # noqa: E402

REFERENCES = HERE.parents[1] / "references"
READ = ("variant", "reference", "reference_alt_differs", "other_allele")


def group(status: str) -> str:
    """Семь технических состояний сводятся к четырём, понятным человеку."""
    if status == "variant":
        return "variant"
    if status in READ:
        return "reference"
    return "nocall" if status == "nocall" else "absent"


def label(kind: str, platform: str) -> str:
    absent = "нет на чипе" if platform == "chip" else "нет в файле"
    return {"variant": "вариант есть", "reference": "эталон", "nocall": "не прочитано", "absent": absent}[kind]


def read_tsv(path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader((line for line in fh if not line.startswith("#")), delimiter="\t"))


def gene_rows(genes: list[dict], records: dict) -> list[dict]:
    """Доля известных патогенных вариантов каждого гена, которые файл прочитал."""
    count, found = defaultdict(Counter), defaultdict(list)
    for group_ in records.values():
        for r in group_:
            sig = rules.parse_significance(r["clnsig"])
            if not sig["pathogenic"] or sig["conflicting"] or rules.stars(r["revstat"]) < 1:
                continue
            kind = group(r["status"])
            count[r["gene"]][kind] += 1
            if kind == "variant":
                found[r["gene"]].append(r["rsid"] or r["id"])
    out = []
    for g in genes:
        c = count[g["gene"]]
        known, read = sum(c.values()), c["variant"] + c["reference"]
        out.append({**g, "known": known, "read": read, "nocall": c["nocall"], "absent": c["absent"],
                    "share": round(read / known, 4) if known else None, "found": found[g["gene"]]})
    return out


def variant_rows(variants: list[dict], records: dict, genotypes: list) -> list[dict]:
    """Состояние каждого варианта из регионального списка и его нынешняя оценка в ClinVar."""
    rows = defaultdict(list)
    for v in variants:
        pos, ref, alt = vg.trim(int(v["pos38"]), v["ref"], v["alt"])
        rows[v["chrom"], pos].append({**v, "chrom": v["chrom"], "pos": pos, "ref": ref, "alt": alt,
                                      "status": "absent", "copies": 0, "genotype": ""})
    screen.match(genotypes, rows)
    out = []
    for key, group_ in rows.items():
        for r in group_:
            now = next((x for x in records.get(key, ()) if (x["ref"], x["alt"]) == (r["ref"], r["alt"])), None)
            r["kind"] = group(r["status"])
            if r["kind"] in ("nocall", "absent"):
                r["genotype"] = ""    # запись есть, но она про другой вариант в этой точке
            r["clnsig"] = now["clnsig"] if now else ""
            r["stars"] = rules.stars(now["revstat"]) if now else None
            out.append({k: r[k] for k in ("gene", "name", "rsid", "chrom", "pos", "ref", "alt", "disease", "source",
                                          "status", "kind", "copies", "genotype", "clnsig", "stars")})
    order = {v["rsid"]: i for i, v in enumerate(variants)}
    return sorted(out, key=lambda r: order[r["rsid"]])


def to_markdown(meta: dict, clin_meta: dict, genes: list[dict], variants: list[dict]) -> str:
    platform = meta.get("platform", "chip")
    known, read = sum(g["known"] for g in genes), sum(g["read"] for g in genes)
    kinds = Counter(v["kind"] for v in variants)
    out = ["# coverage — что файл проверил", "",
           "> Результат навыка `coverage_report`. «Эталон» значит «прочитано, этого варианта нет».",
           "> «Не прочитано» и «нет на чипе» не значат ничего: их нельзя пересказывать как «не найдено».", "",
           f"- ClinVar: выпуск {clin_meta.get('fileDate', 'дата не указана')}, GRCh38",
           f"- Файл: {meta.get('source')}, {platform}",
           f"- **Гены ACMG SF: прочитано {read} из {known} известных патогенных вариантов "
           f"({read / max(1, known):.1%}).** Слово «чисто» для этих генов не использовать.",
           "- Частые варианты: " + ", ".join(f"{label(k, platform)} — {kinds[k]}"
                                             for k in ("variant", "reference", "nocall", "absent") if kinds[k]), "",
           "## Гены ACMG SF v3.3", "",
           "Прочитано — доля известных патогенных вариантов гена (ClinVar, от одной звезды), для которых в файле "
           "есть генотип. Крупные делеции и дупликации сюда не входят, чип их не видит.", ""]
    for area in dict.fromkeys(g["area"] for g in genes):
        out += [f"### {area}", "", "| Ген | Состояние | Прочитано | Найдено |", "|---|---|---|---|"]
        for g in (x for x in genes if x["area"] == area):
            share = "нет записей ClinVar" if g["share"] is None else f"{g['read']} из {g['known']} ({g['share']:.0%})"
            hit = ", ".join(g["found"]) + ", см. screening.md" if g["found"] else "—"
            out.append(f"| {g['gene']} | {g['condition']} ({g['inheritance']}) | {share} | {hit} |")
        out.append("")
    out += ["## Варианты, частые в России", "",
            "| Ген | Вариант | rsID | Состояние | Генотип | Болезнь |", "|---|---|---|---|---|---|"]
    for v in variants:
        out.append(f"| {v['gene']} | {v['name']} | {v['rsid']} | {label(v['kind'], platform)} | "
                   f"{v['genotype'] or '—'} | {v['disease']} |")
    out += ["", "Инделы на чипе читаются хуже одиночных замен: «эталон» для них не заменяет клинический тест.",
            "Источники и перечень того, что чип не видит, — в `references/regional_variants.tsv`."]
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Покрытие генов ACMG SF и частых вариантов")
    ap.add_argument("--genotypes", required=True, help="genotypes.tsv.gz из genotype_intake")
    ap.add_argument("--clinvar", default=screen.CACHE / "clinvar.vcf.gz", help="ClinVar VCF, GRCh38")
    ap.add_argument("--genes", default=REFERENCES / "acmg_sf_v3.3.tsv", help="список генов (TSV)")
    ap.add_argument("--variants", default=REFERENCES / "regional_variants.tsv", help="список вариантов (TSV)")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    if not Path(a.clinvar).is_file():
        raise vg.InputError(f"нет {a.clinvar}: сначала fetch_refs.py clinvar")
    genes, variants = read_tsv(a.genes), read_tsv(a.variants)
    meta, stream = vg.read_table(a.genotypes)
    clin_meta, records = screen.load_clinvar(a.clinvar)
    names = {g["gene"] for g in genes}
    records = {k: rs for k, rs in records.items() if any(r["gene"] in names for r in rs)}
    places = {(v["chrom"], int(v["pos38"])) for v in variants}
    # Оставляем в памяти только нужное: индел в файле может начинаться чуть раньше варианта.
    near = {(c, p + d) for c, p in places | set(records) for d in range(-3, 4)}
    genotypes = [g for g in stream if (g.chrom38, g.pos38) in near or len(g.ref) > 1]
    screen.match(genotypes, records)
    result = {"clinvar": clin_meta, "sample": meta, "genes": gene_rows(genes, records),
              "variants": variant_rows(variants, records, genotypes)}

    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "coverage.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "coverage.md").write_text(to_markdown(meta, clin_meta, result["genes"], result["variants"]),
                                     encoding="utf-8")
    known, read = sum(g["known"] for g in result["genes"]), sum(g["read"] for g in result["genes"])
    kinds = Counter(v["kind"] for v in result["variants"])
    print(f"Гены: прочитано {read} из {known} патогенных вариантов ({read / max(1, known):.1%})")
    print("Частые варианты: " + ", ".join(f"{label(k, meta.get('platform', 'chip'))} {n}" for k, n in kinds.items()))
    print(f"Записано: {out}/coverage.md, coverage.json")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, ValueError) as e:
        sys.exit(f"ошибка: {e}")
