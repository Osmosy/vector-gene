# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Дозапрашивает частоту gnomAD для находок без af и пересобирает вывод.

  uv run frequencies.py --genetic data/patient/genetic

Для каждой находки, кроме уже частых маркеров, у которой af пуст, запрашивает
gnomAD по координатам и аллелям (chrom-pos-ref-alt), а не только по rsID. Пишет
af и af_source в screening.json и заново вызывает judge. Если база недоступна,
находка получает раздел «Частота не проверена, вывода нет»; работа не встаёт.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve()
ROOT = HERE.parents[4]
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parents[2] / "interpretation_rules" / "scripts"))
import rules  # noqa: E402
import screen  # noqa: E402

GNOMAD = ROOT / "skills" / "science" / "gnomad_database" / "scripts" / "get_variant_frequency.py"


def variant_id(h: dict) -> str:
    """Координаты и аллели GRCh38; rsID может отсутствовать (PTCSC2)."""
    chrom = str(h.get("chrom", "")).removeprefix("chr")
    return f"{chrom}-{h.get('pos')}-{h.get('ref')}-{h.get('alt')}"


def parse_af(payload: dict) -> float | None:
    v = (payload or {}).get("data", {}).get("variant")
    if not v:
        return None
    vals = []
    for key in ("exome", "genome"):
        af = (v.get(key) or {}).get("af")
        if af is not None:
            vals.append(float(af))
    return max(vals) if vals else None


def lookup_gnomad(h: dict, dataset: str | None = None) -> float | None:
    """Один запрос навыком gnomAD; ошибка/недоступность — None, не исключение."""
    if os.environ.get("VECTOR_GENE_OFFLINE") == "1":
        return None
    vid = variant_id(h)
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "frequency.json"
        cmd = ["uv", "run", str(GNOMAD), "--variant_id", vid, "--output", str(out)]
        if dataset:
            cmd += ["--dataset", dataset]
        try:
            proc = subprocess.run(cmd, cwd=ROOT, stdin=subprocess.DEVNULL,
                                  capture_output=True, text=True, timeout=120)
        except (OSError, subprocess.TimeoutExpired):
            return None
        if proc.returncode or not out.is_file():
            return None
        try:
            return parse_af(json.loads(out.read_text(encoding="utf-8")))
        except (OSError, json.JSONDecodeError, ValueError):
            return None


def enrich(screening_path: str | Path, genotypes_path: str | Path, gencc_path: str | Path | None = None,
           lookup=None) -> dict:
    """Заполнить af/af_source, перевызвать judge и переписать screening.json/md."""
    screening_path = Path(screening_path)
    data = json.loads(screening_path.read_text(encoding="utf-8"))
    hits = data.get("findings", [])
    lookup = lookup or lookup_gnomad
    for h in hits:
        if h.get("tier") == "common":
            continue
        if not h.get("rsid") and h.get("file_id"):
            h["rsid"] = str(h["file_id"]).split(";")[0]
        if h.get("af") is None:
            try:
                af = lookup(h)
            except Exception:  # noqa: BLE001 — база может упасть на любой позиции
                af = None
            if af is None:
                h["frequency_unchecked"] = True
                h["af_source"] = "недоступно"
            else:
                h["af"] = af
                h["af_source"] = "gnomAD"
                h.pop("frequency_unchecked", None)
        elif not h.get("af_source"):
            h["af_source"] = "ClinVar"
    gencc = Path(gencc_path) if gencc_path else screen.CACHE / "gencc-submissions.tsv"
    moi_loaded = gencc.is_file()
    screen.judge(hits, rules.Inheritance(gencc if moi_loaded else None), data.get("sample", {}))
    order = list(rules.TIERS)
    hits.sort(key=lambda h: (order.index(h["tier"]), -h.get("stars", 0), h.get("gene", ""), h.get("pos", 0)))
    data["findings"] = hits
    screening_path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    out = screening_path.parent
    (out / "screening.md").write_text(
        screen.to_markdown(data.get("sample", {}), data.get("clinvar", {}), data.get("stats", {}),
                           hits, moi_loaded, any(h.get("af_source") == "gnomAD" for h in hits)),
        encoding="utf-8")
    return data


def main() -> int:
    ap = argparse.ArgumentParser(description="Дозапросить частоты gnomAD и пересобрать вывод")
    ap.add_argument("--genetic", required=True, help="каталог с screening.json и genotypes.tsv.gz")
    ap.add_argument("--gencc", default=None, help="GenCC TSV (по умолчанию из кеша)")
    ap.add_argument("--dataset", default=None, help="набор gnomAD (по умолчанию из навыка)")
    a = ap.parse_args()
    d = Path(a.genetic)
    path = d / "screening.json"
    if not path.is_file():
        raise SystemExit(f"ошибка: нет {path}: сначала local_screening")
    lookup = lambda h: lookup_gnomad(h, a.dataset)  # noqa: E731
    data = enrich(path, d / "genotypes.tsv.gz", a.gencc, lookup)
    unchecked = sum(h["tier"] == "unchecked" for h in data["findings"])
    print(f"Частоты: gnomAD; не проверено: {unchecked}")
    print(f"Записано: {path}, screening.md")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, json.JSONDecodeError) as e:
        sys.exit(f"ошибка: {e}")
