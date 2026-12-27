# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Сверка генотипов с ClinVar на своей машине. Сеть не используется.

  uv run screen.py --genotypes data/patient/genetic/genotypes.tsv.gz --out-dir data/patient/genetic

Справочники берутся из каталога fetch_refs.py; пути можно задать явно.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[2] / "_lib"))
sys.path.insert(0, str(HERE.parents[2] / "interpretation_rules" / "scripts"))
import rules  # noqa: E402
import vgkit as vg  # noqa: E402

CACHE = Path(os.environ.get("VECTOR_GENE_CACHE", Path.home() / ".cache" / "vector-gene"))
RANK = {s: i for i, s in enumerate(
    ("variant", "other_allele", "reference", "reference_alt_differs", "nocall", "not_tested", "absent"))}
STATUS_RU = {
    "variant": "вариант есть",
    "reference": "прочитан эталон",
    "reference_alt_differs": "прочитан эталон, ALT в файле другой",
    "other_allele": "прочитан третий аллель",
    "nocall": "есть в файле, не прочитано",
    "not_tested": "в позиции проверяется другой вариант",
    "absent": "нет в файле",
}


def parse_info(text: str) -> dict:
    return dict(x.split("=", 1) for x in text.split(";") if "=" in x)


def load_clinvar(path) -> tuple[dict, dict]:
    """Записи ClinVar, которые важны для отчёта, по ключу (хромосома, позиция)."""
    meta, rows = {}, defaultdict(list)
    with vg.open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                for key in ("fileDate", "reference"):
                    if line.startswith(f"##{key}="):
                        meta[key] = line.strip().split("=", 1)[1]
                continue
            f = line.rstrip("\n").split("\t")
            if "CLNSIG=" not in f[7]:
                continue
            info = parse_info(f[7])
            sig, conf = info.get("CLNSIG", ""), info.get("CLNSIGCONF", "")
            if not rules.relevant(sig, conf) or not re.fullmatch(r"[ACGT]+", f[3] + f[4]):
                continue
            pos, ref, alt = vg.trim(int(f[1]), f[3], f[4])
            freqs = [float(info[k]) for k in ("AF_EXAC", "AF_ESP", "AF_TGP") if info.get(k)]
            gene = info.get("GENEINFO", "").split("|")[0].split(":")[0]
            rows[vg.norm_chrom(f[0]), pos].append({
                "id": f[2], "chrom": vg.norm_chrom(f[0]), "pos": pos, "ref": ref, "alt": alt, "gene": gene,
                "rsid": "rs" + info["RS"].split("|")[0] if info.get("RS") else "",
                "hgvs": info.get("CLNHGVS", ""), "clnsig": sig, "conf": conf,
                "revstat": info.get("CLNREVSTAT", ""), "disease": info.get("CLNDN", ""),
                "mondo": re.findall(r"MONDO:(MONDO:\d+)", info.get("CLNDISDB", "")),
                "consequence": info.get("MC", "").split(",")[0].partition("|")[2],
                "af": max(freqs) if freqs else None, "status": "absent", "copies": 0,
            })
    if "38" not in meta.get("reference", "38"):
        raise vg.InputError(f"ClinVar в сборке {meta['reference']}, нужна GRCh38")
    return meta, rows


def match(genotypes, rows) -> None:
    for g in genotypes:
        if not g.pos38:
            continue
        places = {g.pos38}
        if len(g.ref) > 1 or "," in g.alt or len(g.alt) > 1:
            places |= {vg.trim(g.pos38, g.ref, a)[0] for a in g.alt.split(",") if a}
        for pos in places:
            for r in rows.get((g.chrom38, pos), ()):
                status, copies = vg.compare(g, r["pos"], r["ref"], r["alt"])
                if RANK[status] < RANK[r["status"]]:
                    r.update(status=status, copies=copies, n_alleles=len(g.alleles),
                             genotype="/".join(g.alleles), file_id=g.id,
                             source=f"{g.chrom}:{g.pos}")


def add_frequencies(path, hits) -> None:
    want = defaultdict(list)
    for h in hits:
        want[h["chrom"], h["pos"]].append(h)
    with vg.open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            key = (vg.norm_chrom(f[0]), int(f[1]))
            # Индел в файле частот может начинаться на несколько нуклеотидов раньше.
            if key not in want and len(f[3]) == 1:
                continue
            values = parse_info(f[7].strip()).get("AF", "").split(",")
            for alt, value in zip(f[4].split(","), values):
                pos, ref, short = vg.trim(key[1], f[3], alt)
                for h in want.get((key[0], pos), ()):
                    if (h["ref"], h["alt"]) == (ref, short) and value not in ("", "."):
                        h["af"] = max(float(value), h["af"] or 0.0)
                        h["af_source"] = "gnomAD"


def judge(hits, moi, meta) -> None:
    sex, platform = meta.get("sex", "undetermined"), meta.get("platform", "chip")
    hets = Counter(h["gene"] for h in hits
                   if h["copies"] == 1 and rules.parse_significance(h["clnsig"])["pathogenic"])
    for h in hits:
        codes, basis = moi.lookup(h["gene"], h["mondo"])
        h["moi"] = sorted(codes)
        h.update(rules.classify(
            clnsig=h["clnsig"], revstat=h["revstat"], conf=h["conf"], chrom=h["chrom"],
            copies=h["copies"], n_alleles=h["n_alleles"], moi=codes, moi_basis=basis, af=h["af"],
            sex=sex, platform=platform,
            other_hits=hets[h["gene"]] - (h["copies"] == 1),
            frequency_unchecked=h.get("frequency_unchecked", False)))


def to_markdown(meta, clin_meta, stats, hits, moi_loaded, freq_loaded) -> str:
    tested = sum(stats.get(k, 0) for k in ("variant", "reference", "reference_alt_differs", "other_allele"))
    total = sum(stats.values())
    out = ["# screening — сверка с ClinVar", "",
           "> Результат навыка `local_screening`. Не диагноз. Клинические следствия записываются в",
           "> `HYPOTHESES.md` с пометкой «требует проверки врачом».", "",
           f"- ClinVar: выпуск {clin_meta.get('fileDate', 'дата не указана')}, GRCh38",
           f"- Файл: {meta.get('source')}, {meta.get('platform')}",
           f"- Тип наследования: {'GenCC' if moi_loaded else 'не загружен, все выводы о нём опущены'}",
           f"- Частоты: {'gnomAD и поля ClinVar' if freq_loaded else 'только поля ClinVar (ExAC, ESP, 1000G)'}",
           f"- **Проверено {tested} из {total} известных патогенных вариантов ({tested / max(1, total):.1%}).** "
           "Для остальных «не найдено» ничего не значит.", ""]
    for tier, title in rules.TIERS.items():
        group = [h for h in hits if h["tier"] == tier]
        if not group:
            continue
        out += [f"## {title}: {len(group)}", ""]
        if tier == "common":
            out += [group[0]["why"][0] + " Частота от 5 %, поэтому без разбора:", "",
                    ", ".join(f"{h['gene'] or '—'} {h['rsid']} {h['genotype']}" for h in group) + ".", ""]
            continue
        for h in group:
            name = h["hgvs"] or f"{h['chrom']}:{h['pos']}{h['ref']}>{h['alt']}"
            af = "нет данных" if h["af"] is None else f"{h['af']:.3%}"
            out += [f"### {h['gene'] or 'ген не указан'} — {h['rsid'] or h['id']}", "",
                    f"- Вариант: `{name}`, генотип {h['genotype']} ({h['zygosity']}), {h['consequence'] or 'тип не указан'}",
                    f"- ClinVar {h['id']}: {h['clnsig'].replace('_', ' ')}, звёзд {h['stars']}",
                    f"- Болезнь: {h['disease'].replace('_', ' ').replace('|', '; ')[:220] or 'не указана'}",
                    f"- Наследование: {', '.join(h['moi']) or 'не найдено'}. Частота: {af}"]
            out += [f"- {w}" for w in h["why"]] + [f"- **{c}**" for c in h["confirm"]] + [""]
    if not hits:
        out += ["Совпадений нет.", ""]
    out += ["## Что проверено", "", "| Состояние | Патогенных вариантов |", "|---|---|"]
    out += [f"| {STATUS_RU[s]} | {stats.get(s, 0)} |" for s in RANK if stats.get(s, 0)]
    out += ["", "Варианты неопределённого значения и доброкачественные не выводятся. "
                "Перед отчётом перепроверить каждую находку в живом ClinVar: выпуск мог устареть."]
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description="Локальная сверка генотипов с ClinVar")
    ap.add_argument("--genotypes", required=True, help="genotypes.tsv.gz из genotype_intake")
    ap.add_argument("--clinvar", default=CACHE / "clinvar.vcf.gz", help="ClinVar VCF, GRCh38")
    ap.add_argument("--gencc", default=CACHE / "gencc-submissions.tsv", help="выгрузка GenCC (TSV)")
    ap.add_argument("--gnomad-af", default=CACHE / "af-only-gnomad.hg38.vcf.gz", help="частоты, необязательно")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    if not Path(a.clinvar).is_file():
        raise vg.InputError(f"нет {a.clinvar}: сначала fetch_refs.py clinvar")
    meta, genotypes = vg.read_table(a.genotypes)
    clin_meta, rows = load_clinvar(a.clinvar)
    match(genotypes, rows)

    everything = [r for group in rows.values() for r in group]
    stats = Counter(r["status"] for r in everything
                    if (p := rules.parse_significance(r["clnsig"]))["pathogenic"] and not p["conflicting"])
    hits = [r for r in everything if r["status"] == "variant"]
    freq_loaded = Path(a.gnomad_af).is_file()
    if freq_loaded and hits:
        print("Читаю частоты gnomAD, это занимает несколько минут…", file=sys.stderr)
        add_frequencies(a.gnomad_af, hits)
    moi_loaded = Path(a.gencc).is_file()
    judge(hits, rules.Inheritance(a.gencc if moi_loaded else None), meta)
    order = list(rules.TIERS)
    hits.sort(key=lambda h: (order.index(h["tier"]), -h["stars"], h["gene"], h["pos"]))

    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "screening.json").write_text(json.dumps(
        {"clinvar": clin_meta, "sample": meta, "stats": dict(stats), "findings": hits},
        ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "screening.md").write_text(
        to_markdown(meta, clin_meta, stats, hits, moi_loaded, freq_loaded), encoding="utf-8")
    with (out / "screening_checked.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "rsid", "clinvar_id", "chrom", "pos38", "ref", "alt", "clnsig", "status", "genotype"])
        for r in sorted(everything, key=lambda r: (r["gene"], r["pos"])):
            if r["status"] != "absent":
                w.writerow([r["gene"], r["rsid"], r["id"], r["chrom"], r["pos"], r["ref"], r["alt"],
                            r["clnsig"], r["status"], r.get("genotype", "")])
    for tier, title in rules.TIERS.items():
        n = sum(h["tier"] == tier for h in hits)
        if n:
            print(f"{title}: {n}")
    if not moi_loaded:
        print("  ! GenCC не найден: тип наследования не определяется (fetch_refs.py gencc)")
    print(f"Записано: {out}/screening.md, screening.json, screening_checked.tsv")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, ValueError) as e:
        sys.exit(f"ошибка: {e}")
