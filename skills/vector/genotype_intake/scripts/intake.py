# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Приём генетического файла: проверка качества и перевод в GRCh38. Работает локально.

  uv run intake.py data/patient/genetic/raw/sample.vcf --chain ~/.cache/vector-gene/GRCh37_to_GRCh38.chain.gz \
      --out-dir data/patient/genetic

Создаёт genotypes.tsv.gz (нормализованная таблица), intake.json и intake.md.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "_lib"))
import vgkit as vg  # noqa: E402

PAR_X = {"GRCh37": ((60001, 2699520), (154931044, 155260560)),
         "GRCh38": ((10001, 2781479), (155701383, 156030895))}


def survey(path, sample):
    """Первый проход: всё, что нужно знать о файле до перевода координат."""
    meta: dict = {}
    votes, states, by_chrom = Counter(), Counter(), Counter()
    called = Counter()
    zyg = Counter()
    mt: list[tuple[int, str]] = []
    x_sites: list[tuple[int, str]] = []
    haploid_x = 0
    for g in vg.read_genotypes(path, sample, meta):
        states[g.state] += 1
        by_chrom[g.chrom] += 1
        v = vg.build_vote(g.id.split(";")[0], g.chrom, g.pos)
        if v:
            votes[v] += 1
        if g.chrom == "MT" and (g.ref or g.a1):
            mt.append((g.pos, g.ref or g.a1))
        if g.state != "ok":
            if g.chrom == "X":
                x_sites.append((g.pos, "nocall"))
            continue
        called[g.chrom] += 1
        het = bool(g.a2) and g.a1 != g.a2
        if g.chrom in vg.AUTOSOMES:
            zyg["het" if het else ("ref" if g.ref and g.a1 == g.ref else "hom")] += 1
        elif g.chrom == "X":
            haploid_x += not g.a2
            x_sites.append((g.pos, "het" if het else "hom"))
    return meta, votes, states, by_chrom, called, zyg, mt, x_sites, haploid_x


def infer_sex(build, x_sites, haploid_x, by_chrom, called, zyg) -> dict:
    """Совместимость с XX или XY. Это проверка файла, а не утверждение о человеке."""
    par = PAR_X[build]
    calls = Counter(kind for pos, kind in x_sites if not any(a <= pos <= b for a, b in par))
    n = calls["het"] + calls["hom"]
    auto = sum(zyg.values())
    res = {
        "x_called": n,
        "x_nocall": calls["nocall"],
        "x_het_share": round(calls["het"] / n, 4) if n else None,
        "autosomal_het_share": round(zyg["het"] / auto, 4) if auto else None,
        "y_markers": by_chrom["Y"],
        "y_called": called["Y"],
    }
    verdict, why = "undetermined", "мало данных по X"
    if n >= 200 and auto and zyg["het"]:
        ratio = (calls["het"] / n) / (zyg["het"] / auto)
        y_ok = called["Y"] >= 20 and called["Y"] / max(1, by_chrom["Y"]) >= 0.5
        nocall_share = calls["nocall"] / (n + calls["nocall"])
        if ratio >= 0.4 and not y_ok:
            verdict, why = "XX", "на X есть гетерозиготы, Y не прочитана"
        elif ratio <= 0.05 and y_ok:
            verdict, why = "XY", "на X нет гетерозигот, Y прочитана"
        elif ratio <= 0.05 and not by_chrom["Y"]:
            why = ("на X нет гетерозигот, но и Y в файле нет: либо XY без выгрузки Y, "
                   "либо гетерозиготы на X заменены пропусками")
            if nocall_share > 0.25:
                why += f" (непрочитанных на X {nocall_share:.0%})"
        else:
            why = "признаки X и Y противоречат друг другу"
    res.update(verdict=verdict, why=why)
    return res


def guess_platform(meta, zyg, total) -> tuple[str, str]:
    if meta["format"] == "table":
        return "chip", "таблица генотипов"
    ref_share = zyg["ref"] / max(1, sum(zyg.values()))
    if total < 3_000_000 and ref_share > 0.2:
        return "chip", f"{total} позиций, эталонных гомозигот {ref_share:.0%}"
    return "sequencing", f"{total} позиций, эталонных гомозигот {ref_share:.0%}"


def notes_for(r: dict) -> list[str]:
    out = []
    rate = r["call_rate"]
    if rate < 0.95:
        out.append(f"Прочитано {rate:.1%} маркеров, для чипа ожидают не меньше 95–97 %. "
                   "«Не прочитано» нельзя считать эталоном.")
    if r["mt"]["reference"] == "NC_001807":
        out.append("Координаты мтДНК даны по старой последовательности NC_001807 (hg19 chrM), "
                   "а базы используют rCRS. Позиции пересчитаны. Без пересчёта сервисы находят "
                   "ложные мутации, например m.12706T>C.")
    if r["mt"]["reference"] == "unknown" and r["mt"]["total"]:
        out.append("Систему координат мтДНК определить не удалось: мтДНК исключена из анализа.")
    if r["sex"]["verdict"] == "undetermined":
        out.append(f"Набор половых хромосом по файлу не определён: {r['sex']['why']}.")
    if r["lift"]["failed"]:
        out.append(f"В GRCh38 не переведено {r['lift']['failed']} маркеров, они не анализируются.")
    if r["variants_only"]:
        out.append("В файле только отличия от эталона: отсутствие позиции не отличить от непрочитанной.")
    if r["states"].get("indel_code"):
        out.append(f"{r['states']['indel_code']} инделов записаны кодами I/D без последовательности: "
                   "сверить их с базами нельзя.")
    if r["states"].get("filtered"):
        out.append(f"{r['states']['filtered']} записей не прошли FILTER и считаются непрочитанными.")
    return out


def to_markdown(r: dict) -> str:
    sex = {"XX": "совместимо с XX", "XY": "совместимо с XY"}.get(r["sex"]["verdict"], "не определён")
    lines = [
        "# intake — проверка файла", "",
        "> Технический отчёт навыка `genotype_intake`. Клинических выводов здесь нет.", "",
        "| Показатель | Значение |", "|---|---|",
        f"| Формат | {r['format']} |",
        f"| Тип данных | {r['platform']} ({r['platform_why']}) |",
        f"| Сборка | {r['build']} ({r['build_why']}) |",
        f"| Маркеров | {r['total']} |",
        f"| Прочитано | {r['call_rate']:.1%} |",
        f"| Переведено в GRCh38 | {r['lift']['ok']} из {r['total']} |",
        f"| Координаты мтДНК | {r['mt']['reference']}, маркеров {r['mt']['total']} |",
        f"| Половые хромосомы | {sex} |",
        "", "## На что обратить внимание", "",
    ]
    lines += [f"- {n}" for n in r["notes"]] or ["- Замечаний нет."]
    lines += ["", "## Прочитано по хромосомам", "", "| Хромосома | Маркеров | Прочитано |", "|---|---|---|"]
    lines += [f"| {c} | {v['markers']} | {v['called'] / v['markers']:.1%} |" for c, v in r["by_chrom"].items()]
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Приём генетического файла: качество и перевод в GRCh38")
    ap.add_argument("input", help="VCF(.gz) или таблица 23andMe / Genotek / AncestryDNA / MyHeritage")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--chain", help="chain-файл GRCh37→GRCh38 (fetch_refs.py chain); для GRCh38 не нужен")
    ap.add_argument("--build", choices=("GRCh37", "GRCh38"), help="задать сборку вручную")
    ap.add_argument("--platform", choices=("chip", "sequencing"), help="задать тип данных вручную")
    ap.add_argument("--sample", help="имя образца в VCF с несколькими образцами")
    a = ap.parse_args()

    meta, votes, states, by_chrom, called, zyg, mt, x_sites, haploid_x = survey(a.input, a.sample)
    total = sum(states.values())
    if not total:
        raise vg.InputError("в файле нет ни одного маркера")
    build, why = (a.build, "задана вручную") if a.build else vg.decide_build(meta.get("header", []), votes)
    if build == "GRCh37" and not a.chain:
        raise vg.InputError("файл в GRCh37: нужен --chain (скачать: local_screening/scripts/fetch_refs.py chain)")
    chain = vg.Chain(a.chain) if build == "GRCh37" else None
    mt_ref, mt_stats = vg.detect_mt_reference(mt, vg.load_rcrs())
    platform, platform_why = (a.platform, "задан вручную") if a.platform else guess_platform(meta, zyg, total)
    sex = infer_sex(build, x_sites, haploid_x, by_chrom, called, zyg)

    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    lift = Counter()
    with gzip.open(out / "genotypes.tsv.gz", "wt", encoding="utf-8", newline="\n") as fh:
        vg.write_header(fh, {"source": Path(a.input).name, "build": build, "mt_reference": mt_ref,
                             "platform": platform, "sex": sex["verdict"]})
        for g in vg.read_genotypes(a.input, a.sample):
            if g.chrom == "MT":
                pos = {"rCRS": g.pos, "NC_001807": vg.yoruba_to_rcrs(g.pos)}.get(mt_ref)
                g = g._replace(chrom38="MT", pos38=pos) if pos else g
            else:
                g = vg.lift_geno(g, chain)
            lift["ok" if g.pos38 else "failed"] += 1
            lift["reverse_strand"] += g.strand == "-"
            vg.write_row(fh, g)

    order = [*map(str, range(1, 23)), "X", "Y", "MT"]
    report = {
        "source": Path(a.input).name, "format": meta["format"], "platform": platform,
        "platform_why": platform_why, "build": build, "build_why": why, "total": total,
        "call_rate": round(states["ok"] / total, 5), "states": dict(states),
        "variants_only": meta["format"] == "vcf" and not zyg["ref"],
        "other_contigs": meta.get("other_contigs", 0), "bad_lines": meta.get("bad_lines", 0),
        "lift": {k: lift[k] for k in ("ok", "failed", "reverse_strand")},
        "mt": {"reference": mt_ref, "total": by_chrom["MT"], **mt_stats}, "sex": sex,
        "by_chrom": {c: {"markers": by_chrom[c], "called": called[c]} for c in order if by_chrom[c]},
    }
    report["notes"] = notes_for(report)
    (out / "intake.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "intake.md").write_text(to_markdown(report), encoding="utf-8")
    print(f"{report['build']} · {platform} · {total} маркеров · прочитано {report['call_rate']:.1%} · мтДНК {mt_ref}")
    for n in report["notes"]:
        print(f"  ! {n}")
    print(f"Записано: {out}/genotypes.tsv.gz, intake.json, intake.md")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except vg.InputError as e:
        sys.exit(f"ошибка: {e}")
