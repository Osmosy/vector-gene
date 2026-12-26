# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Полигенные оценки: место человека в эталонной выборке. Сеть нужна только команде build.

  uv run pgs.py build                      # один раз: веса PGS Catalog и генотипы выборки 1000 Genomes
  uv run pgs.py score --genotypes …/genotypes.tsv.gz --out-dir …
  uv run pgs.py score --genotypes … --imputed 'data/patient/genetic/imputed/chr{chrom}.vcf.gz' --out-dir …

build запрашивает позиции из опубликованных оценок, одинаковые для всех; о человеке ничего не уходит.

Число баллов само по себе не значит ничего. Поэтому оценка считается для человека и для людей из
выборки по одному и тому же набору прочитанных вариантов, а отчёт показывает место в выборке и то,
насколько неполный набор представляет полную оценку. Если плохо — результат не выводится.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
for sub in ("_lib", "local_screening/scripts"):
    sys.path.insert(0, str(HERE.parents[2] / sub))
import vgkit as vg  # noqa: E402
from screen import CACHE  # noqa: E402
from tabix import Tabix, fetch_url  # noqa: E402

REFERENCES = HERE.parents[1] / "references"
SCORING = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores/{id}/ScoringFiles/Harmonized/{id}_hmPOS_GRCh38.txt.gz"
KG = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
PANEL = KG + ("working/20220422_3202_phased_SNV_INDEL_SV/"
              "1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")
SAMPLES = KG + "20130606_g1k_3202_samples_ped_population.txt"
MIN_PANEL = 0.85        # доля вариантов оценки, которые должны найтись в выборке
MIN_RELIABILITY = 0.9   # r² между неполной и полной оценкой; ниже результат не показывается


# ---------- подготовка: веса и выборка ----------

def parse_scoring(lines) -> tuple[dict, list[dict], int]:
    """Файл PGS Catalog → варианты с двумя известными аллелями на аутосомах. Третье — число всех строк."""
    meta, header, out, total = {}, None, [], 0
    for line in lines:
        line = line.rstrip("\r\n")
        if line.startswith("#"):
            key, eq, value = line.lstrip("#").partition("=")
            if eq:
                meta[key] = value
            continue
        if header is None:
            header = line.split("\t")
            if not {"effect_allele", "effect_weight", "hm_chr", "hm_pos"} <= set(header):
                raise vg.InputError("в файле оценки нет нужных колонок: нужен вариант hmPOS_GRCh38")
            continue
        r = dict(zip(header, line.split("\t")))
        total += 1
        effect = r["effect_allele"].upper()
        other = (r.get("other_allele") or r.get("hm_inferOtherAllele") or "").upper()
        if (r["hm_chr"] in vg.AUTOSOMES and r["hm_pos"].isdigit() and effect != other
                and effect and set(effect) <= set("ACGT") and other and set(other) <= set("ACGT")):
            out.append({"chrom": r["hm_chr"], "pos": int(r["hm_pos"]), "effect": effect, "other": other,
                        "weight": float(r["effect_weight"])})
    if meta.get("HmPOS_build", "GRCh38") != "GRCh38":
        raise vg.InputError(f"оценка в сборке {meta['HmPOS_build']}, нужна GRCh38")
    return meta, out, total


def match_panel(v: dict, rows: list[list[str]]) -> tuple[list[str], float] | None:
    """Строка выборки для варианта оценки и вес, приведённый к аллелю ALT."""
    want = {v["effect"], v["other"]}
    flipped = {vg.revcomp(a) for a in want}
    for use, effect in ((want, v["effect"]), (flipped, vg.revcomp(v["effect"]))):
        if use == flipped and want == flipped and effect != v["effect"]:
            continue    # A/T и C/G: по другой цепи выглядят так же, доверяем записи каталога
        for f in rows:
            if int(f[1]) == v["pos"] and {f[3], f[4]} == use:
                return f, v["weight"] if effect == f[4] else -v["weight"]
    return None


def european_founders(text: str) -> set[str]:
    """Европейцы выборки без родителей в ней: родственники сузили бы разброс."""
    rows = [line.split() for line in text.splitlines() if line.strip()]
    col = {name: i for i, name in enumerate(rows[0])}
    return {r[col["SampleID"]] for r in rows[1:]
            if r[col["Superpopulation"]] == "EUR" and r[col["FatherID"]] == "0" and r[col["MotherID"]] == "0"}


def cmd_build(a) -> int:
    out = Path(a.reference)
    out.mkdir(parents=True, exist_ok=True)
    read = lambda src: fetch_url(src) if src.startswith("http") else Path(src).read_bytes()  # noqa: E731
    keep = european_founders(read(a.samples).decode())
    files: dict[str, tuple[Tabix, list[int]]] = {}
    failed = 0
    for info in read_scores(a.scores):
        pid = info["pgs_id"]
        if a.only and pid not in a.only:
            continue
        raw = read(a.scoring.format(id=pid))
        meta, variants, total = parse_scoring(io.StringIO(gzip.decompress(raw).decode("utf-8")))
        rows = []
        for n, v in enumerate(variants, 1):
            if v["chrom"] not in files:
                src = a.panel.format(chrom=v["chrom"])
                files[v["chrom"]] = (Tabix(src, out / "index"), sample_columns(src, keep))
            tab, cols = files[v["chrom"]]
            hit = match_panel(v, list(tab.query(v["chrom"], v["pos"], v["pos"])))
            if hit:
                f, weight = hit
                dosage = "".join(str(f[c].split(":")[0].count("1")) for c in cols)
                rows.append(f"{v['chrom']}\t{v['pos']}\t{f[3]}\t{f[4]}\t{weight!r}\t{dosage}\n")
            if sys.stderr.isatty():
                print(f"\r  {pid}: {n} из {len(variants)}", end="", file=sys.stderr)
        if len(rows) < MIN_PANEL * total:
            failed += 1
            print(f"{pid}: в выборке нашлось {len(rows)} из {total} вариантов, этого мало; пропущено", file=sys.stderr)
            continue
        with gzip.open(out / f"{pid}.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
            fh.write("#" + json.dumps({"pgs_id": pid, "published": total, "used": len(rows), "samples": len(keep),
                                       "population": "1000 Genomes EUR", "license": meta.get("license", ""),
                                       "date": meta.get("HmPOS_date", "")}, ensure_ascii=False) + "\n")
            fh.writelines(rows)
        print(f"{pid}: {info['name']}, вариантов {len(rows)} из {total}")
    print(f"Каталог: {out}")
    return 1 if failed else 0


def sample_columns(src: str, keep: set[str]) -> list[int]:
    """Номера колонок нужных людей из заголовка VCF. Заголовок занимает первые блоки файла."""
    if src.startswith("http"):
        data, size = b"", 1 << 20
        from tabix import inflate
        while b"#CHROM" not in data or b"\n" not in data[data.index(b"#CHROM"):]:
            data = b"".join(block for _, block in inflate(fetch_url(src, 0, size - 1)))
            size *= 2
            if size > 1 << 26:
                raise vg.InputError(f"{src}: не найден заголовок VCF")
        line = data[data.index(b"#CHROM"):].split(b"\n", 1)[0].decode()
    else:
        with vg.open_text(src) as fh:
            line = next(x for x in fh if x.startswith("#CHROM"))
    cols = [i for i, name in enumerate(line.rstrip("\r\n").split("\t")) if i > 8 and name in keep]
    if not cols:
        raise vg.InputError(f"{src}: в файле нет людей из списка выборки")
    return cols


def read_scores(path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader((x for x in fh if not x.startswith("#")), delimiter="\t"))


def read_reference(path) -> tuple[dict, list[dict]]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        meta = json.loads(fh.readline()[1:])
        rows = []
        for line in fh:
            chrom, pos, ref, alt, weight, dosage = line.rstrip("\n").split("\t")
            rows.append({"chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt, "weight": float(weight),
                         "panel": [int(c) for c in dosage]})
    return meta, rows


# ---------- генотип человека ----------

def from_chip(rows_by_pos: dict, v: dict) -> tuple[float, float] | None:
    """(число копий ALT, неопределённость) или None, если позиция не прочитана."""
    pos, ref, alt = vg.trim(v["pos"], v["ref"], v["alt"])
    for g in rows_by_pos.get((v["chrom"], pos), ()):
        status, copies = vg.compare(g, pos, ref, alt)
        if status in ("variant", "reference", "reference_alt_differs") and len(g.alleles) == 2:
            return float(copies), 0.0
    return None


def read_imputed(template: str, wanted: dict[str, set[int]]) -> dict:
    """Импутированные VCF Beagle: ожидаемое число копий и его дисперсия по вероятностям AP1 и AP2."""
    out = {}
    for chrom in sorted(wanted, key=int):
        path = Path(template.format(chrom=chrom))
        if not path.is_file():
            raise vg.InputError(f"нет {path}: импутация сделана не для всех хромосом")
        with vg.open_text(path) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                pos = int(line.split("\t", 2)[1])
                if pos not in wanted[chrom]:
                    continue
                f = line.rstrip("\r\n").split("\t")
                values = dict(zip(f[8].split(":"), f[9].split(":")))
                gt = values["GT"].replace("/", "|").split("|")
                for k, alt in enumerate(f[4].split(",")):
                    pick = lambda key: float(values[key].split(",")[k])  # noqa: B023, E731
                    if "AP1" in values:
                        p, q = pick("AP1"), pick("AP2")
                        out[chrom, pos, f[3], alt] = (p + q, p * (1 - p) + q * (1 - q))
                    elif "IMP" in f[7].split(";"):
                        raise vg.InputError(f"{path}: нет вероятностей AP1 и AP2, запустите Beagle с ap=true")
                    elif "." not in gt:
                        out[chrom, pos, f[3], alt] = (float(gt.count(str(k + 1))), 0.0)
    return out


# ---------- расчёт ----------

def phi(z: float) -> float:
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def moments(values: list[float]) -> tuple[float, float]:
    mean = sum(values) / len(values)
    return mean, math.sqrt(sum((x - mean) ** 2 for x in values) / (len(values) - 1))


def evaluate(variants: list[dict], person: list[tuple[float, float] | None]) -> dict:
    """Место человека в выборке по полной оценке, насколько её позволяют узнать прочитанные варианты.

    Полная оценка человека неизвестна. По выборке видно, как она связана с неполной (r),
    поэтому ожидаемое место — r·z, а разброс — sqrt(1 − r²) плюс неопределённость импутации.
    """
    n = len(variants[0]["panel"])
    read = [(v, p) for v, p in zip(variants, person) if p is not None]
    res = {"variants": len(variants), "read": len(read), "reliability": 0.0, "percentile": None, "interval": None}
    if len(read) < 2:
        return res
    full = [sum(v["weight"] * v["panel"][i] for v in variants) for i in range(n)]
    part = [sum(v["weight"] * v["panel"][i] for v, _ in read) for i in range(n)]
    (mf, sf), (mp, sp) = moments(full), moments(part)
    if not sf or not sp:
        return res
    r = sum((x - mf) * (y - mp) for x, y in zip(full, part)) / ((n - 1) * sf * sp)
    r = min(1.0, max(0.0, r))
    noise = sum(v["weight"] ** 2 * p[1] for v, p in read) / sp ** 2
    z = (sum(v["weight"] * p[0] for v, p in read) - mp) / sp
    spread = math.sqrt(max(0.0, 1 - r * r) + r * r * noise)
    low, mid, high = (phi(r * z + k * spread) for k in (-1.96, 0, 1.96))
    res.update(reliability=round(max(0.0, r * r * (1 - noise)), 3), percentile=round(100 * mid, 1),
               interval=[round(100 * low, 1), round(100 * high, 1)])
    return res


def wording(r: dict) -> str:
    low, high = r["interval"]
    if low >= 80:
        return "выше, чем у большинства"
    if high <= 20:
        return "ниже, чем у большинства"
    return "в обычных пределах"


def to_markdown(meta: dict, results: list[dict], imputed: bool) -> str:
    out = ["# pgs — полигенные оценки", "",
           "> Результат навыка `common_disease_risk`. Место в выборке — не вероятность заболеть: оценка объясняет",
           "> малую часть различий между людьми и не учитывает возраст, вес, курение и семью.", "",
           f"- Файл: {meta.get('source')}, {meta.get('platform')}, {'импутирован' if imputed else 'без импутации'}",
           "- Выборка для сравнения: европейцы 1000 Genomes. Восточных славян в ней нет, поэтому место может быть "
           "сдвинуто.", ""]
    shown = [r for r in results if r["shown"]]
    if shown:
        out += ["| Болезнь | Место в выборке | Вероятный диапазон | Вывод | Прочитано | Оценка |", "|---|---|---|---|---|---|"]
        out += [f"| {r['name']}{SEX_RU.get(r['sex'], '')} | {r['percentile']:.0f} из 100 | "
                f"{r['interval'][0]:.0f}–{r['interval'][1]:.0f} | {wording(r)} | {r['read']} из {r['variants']} | "
                f"[{r['pgs_id']}](https://www.pgscatalog.org/score/{r['pgs_id']}/), {r['citation']} |" for r in shown]
        out.append("")
    hidden = [r for r in results if not r["shown"]]
    if hidden:
        out += ["## Не посчитано", "",
                f"Прочитанные варианты плохо представляют полную оценку (нужно r² от {MIN_RELIABILITY}). "
                + ("" if imputed else "Чипу здесь нужна импутация: `impute.py`."), ""]
        out += [f"- {r['name']}{SEX_RU.get(r['sex'], '')}: прочитано {r['read']} из {r['variants']}, "
                f"r² = {r['reliability']:.2f}" for r in hidden]
        out.append("")
    return "\n".join(out)


SEX_RU = {"XX": " (для женщин)", "XY": " (для мужчин)"}


def cmd_score(a) -> int:
    scores = {s["pgs_id"]: s for s in read_scores(a.scores)}
    refs = {p.name.split(".")[0]: read_reference(p) for p in sorted(Path(a.reference).glob("PGS*.tsv.gz"))}
    refs = {k: v for k, v in refs.items() if k in scores}
    if not refs:
        raise vg.InputError(f"нет подготовленных оценок в {a.reference}: сначала pgs.py build")
    meta, rows = vg.read_table(a.genotypes)
    sex = meta.get("sex", "undetermined")
    if a.imputed:
        wanted: dict[str, set[int]] = {}
        for _, variants in refs.values():
            for v in variants:
                wanted.setdefault(v["chrom"], set()).add(v["pos"])
        imputed = read_imputed(a.imputed, wanted)
        lookup = lambda v: imputed.get((v["chrom"], v["pos"], v["ref"], v["alt"]))  # noqa: E731
    else:
        places = {(v["chrom"], vg.trim(v["pos"], v["ref"], v["alt"])[0]) for _, vs in refs.values() for v in vs}
        by_pos: dict = {}
        for g in rows:
            if (g.chrom38, g.pos38) in places:
                by_pos.setdefault((g.chrom38, g.pos38), []).append(g)
        lookup = lambda v: from_chip(by_pos, v)  # noqa: E731
    results = []
    for pid, info in scores.items():
        if pid not in refs or (info["sex"] and sex in ("XX", "XY") and sex != info["sex"]):
            continue
        ref_meta, variants = refs[pid]
        r = evaluate(variants, [lookup(v) for v in variants])
        results.append({**info, **r, "published": ref_meta["published"],
                        "shown": r["percentile"] is not None and r["reliability"] >= MIN_RELIABILITY})
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "pgs.json").write_text(json.dumps({"sample": meta, "imputed": bool(a.imputed), "scores": results},
                                             ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "pgs.md").write_text(to_markdown(meta, results, bool(a.imputed)), encoding="utf-8")
    for r in results:
        place = f"{r['percentile']:.0f} ({r['interval'][0]:.0f}–{r['interval'][1]:.0f})" if r["shown"] else "не выводится"
        print(f"{r['name']}: {place}, прочитано {r['read']} из {r['variants']}, r² {r['reliability']:.2f}")
    print(f"Записано: {out}/pgs.md, pgs.json")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Полигенные оценки с проверкой полноты")
    ap.add_argument("--scores", default=REFERENCES / "scores.tsv", help="список оценок (TSV)")
    ap.add_argument("--reference", default=CACHE / "pgs", help="каталог подготовленных оценок")
    sub = ap.add_subparsers(dest="command", required=True)
    b = sub.add_parser("build", help="скачать веса и генотипы выборки")
    b.add_argument("only", nargs="*", help="идентификаторы PGS; по умолчанию все из списка")
    b.add_argument("--panel", default=PANEL, help="VCF выборки с индексом .tbi, {chrom} — номер хромосомы")
    b.add_argument("--samples", default=SAMPLES)
    b.add_argument("--scoring", default=SCORING)
    s = sub.add_parser("score", help="посчитать для человека")
    s.add_argument("--genotypes", required=True, help="genotypes.tsv.gz из genotype_intake")
    s.add_argument("--imputed", help="импутированные VCF, {chrom} — номер хромосомы")
    s.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    return cmd_build(a) if a.command == "build" else cmd_score(a)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, OSError) as e:
        sys.exit(f"ошибка: {e}")
