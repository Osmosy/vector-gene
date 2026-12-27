# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Скачивает справочники для локальной сверки. О пациенте наружу не уходит ничего:
запрашиваются целые файлы, одинаковые для всех.

  uv run fetch_refs.py                      # базовый набор: chain clinvar gencc pharmcat
  uv run fetch_refs.py gwas                 # каталог GWAS для common_disease_risk
  uv run fetch_refs.py gnomad-af            # частоты, около 3 ГБ, по явной просьбе
  uv run fetch_refs.py --check              # есть ли выпуски новее; ничего не скачивает
  uv run fetch_refs.py --list

Готовую копию скрипт каждый раз сверяет с сервером и скачивает новую, если она вышла.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

CACHE = Path(os.environ.get("VECTOR_GENE_CACHE", Path.home() / ".cache" / "vector-gene"))
PHARMCAT_TAG = "v3.5.1"
MAX_AGE_DAYS = 7      # если сервер не сообщает, изменился ли файл

SOURCES = {
    "chain": {
        "file": "GRCh37_to_GRCh38.chain.gz", "size": "0,3 МБ", "refresh": False,
        "url": "https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/GRCh37_to_GRCh38.chain.gz",
        "what": "перевод координат GRCh37 → GRCh38 (Ensembl)",
    },
    "clinvar": {
        "file": "clinvar.vcf.gz", "size": "около 200 МБ", "refresh": True, "md5": True,
        "url": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
        "what": "ClinVar, GRCh38",
    },
    "gencc": {
        "file": "gencc-submissions.tsv", "size": "около 30 МБ", "refresh": True, "ask": False,
        "url": "https://thegencc.org/download/action/submissions-export-tsv?format=new",
        "what": "тип наследования по генам (GenCC, CC0; не больше 20 загрузок в день)",
    },
    "gnomad-af": {
        "file": "af-only-gnomad.hg38.vcf.gz", "size": "около 3 ГБ", "refresh": False,
        "url": "https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz",
        "what": "частоты аллелей gnomAD v2 в GRCh38 (набор GATK)",
    },
    "gwas": {
        "file": "gwas-associations.zip", "size": "от 60 МБ", "refresh": True,
        "url": "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
               "gwas-catalog-associations_ontology-annotated-full.zip",
        "what": "все ассоциации каталога GWAS, GRCh38",
    },
    "pharmcat": {
        "file": "PharmCAT", "size": "около 100 МБ", "refresh": False, "git": PHARMCAT_TAG,
        "url": "https://github.com/PharmGKB/PharmCAT",
        "what": f"таблицы аллелей PharmCAT {PHARMCAT_TAG}",
    },
}
BASE = ["chain", "clinvar", "gencc", "pharmcat"]


def digest(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with path.open("rb") as fh:
        while block := fh.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def get(url: str, dest: Path) -> None:
    """Пишем во временный файл: оборванная загрузка не притворится готовой."""
    part = dest.with_name(dest.name + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "vector-gene/2.1"})
    with urllib.request.urlopen(req, timeout=120) as r, part.open("wb") as fh:
        expected = int(r.headers.get("Content-Length") or 0)
        done = 0
        while block := r.read(1 << 20):
            fh.write(block)
            done += len(block)
            if sys.stderr.isatty():
                print(f"\r  {done >> 20} МБ", end="", file=sys.stderr)
    if expected and done != expected:
        raise OSError(f"получено {done} байт из {expected}")
    part.replace(dest)


def newest_tag(url: str) -> str:
    """Последний выпуск вида v1.2.3; предварительные не считаются."""
    out = subprocess.run(["git", "ls-remote", "--tags", url], check=True, timeout=60, capture_output=True, text=True).stdout
    tags = {tuple(map(int, m.groups())): m[0] for m in re.finditer(r"(?<=refs/tags/)v(\d+)\.(\d+)\.(\d+)$", out, re.M)}
    return tags[max(tags)] if tags else ""


def remote_stamp(src: dict) -> str:
    """Метка версии на сервере: MD5, тег или дата изменения. Пусто, если сервер её не сообщает."""
    if src.get("git"):
        return newest_tag(src["url"])
    if src.get("ask") is False:
        return ""
    if src.get("md5"):
        with urllib.request.urlopen(src["url"] + ".md5", timeout=60) as r:
            return r.read().decode().split()[0]
    req = urllib.request.Request(src["url"], method="HEAD", headers={"User-Agent": "vector-gene/2.1"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.headers.get("Last-Modified") or r.headers.get("ETag") or ""


def state(name: str, manifest: dict) -> tuple[str, str]:
    """Сверка копии с сервером: missing, fresh, stale или unknown, и пояснение."""
    src, note = SOURCES[name], manifest.get(name, {})
    dest = CACHE / src["file"]
    if not dest.exists():
        return "missing", "нет на диске"
    if not src["refresh"] and not src.get("git"):
        return "fresh", "не обновляется"
    try:
        stamp = remote_stamp(src)
    except (OSError, subprocess.SubprocessError) as e:
        return "unknown", f"сервер не ответил, свежесть не проверена ({e})"
    if src.get("git"):
        if not stamp or stamp == src["git"]:
            return "fresh", f"{src['git']}, новее нет"
        return "stale", f"закреплена {src['git']}, вышла {stamp}: раздел «Границы» в навыке pharmacogenomics"
    if stamp:
        have = note.get("stamp") or (digest(dest, "md5") if src.get("md5") else "")
        if have:
            return ("fresh", "совпадает с сервером") if have == stamp else ("stale", "на сервере новый выпуск")
    age = (time.time() - note.get("time", dest.stat().st_mtime)) / 86400
    return ("stale" if age >= MAX_AGE_DAYS else "fresh"), f"копии {age:.0f} дн."


def fetch(name: str, force: bool, manifest: dict) -> None:
    src = SOURCES[name]
    dest = CACHE / src["file"]
    if dest.exists() and not force:
        found, why = state(name, manifest)
        if found != "stale" or src.get("git"):
            print(f"{name}: уже есть, {why}" + (f" ({dest})" if found == "fresh" else ""),
                  file=sys.stdout if found == "fresh" else sys.stderr)
            return
        print(f"{name}: {why}, обновляю")
    print(f"{name}: {src['what']}, {src['size']}")
    stamp = ""
    if src.get("git"):
        if dest.exists():
            raise OSError(f"{dest} уже существует; для другой версии удалите каталог сами")
        subprocess.run(["git", "-c", "advice.detachedHead=false", "clone", "-q", "--depth", "1", "--branch",
                        src["git"], src["url"], str(dest)], check=True, timeout=900)
        info = {"version": src["git"]}
    else:
        try:
            stamp = remote_stamp(src)
        except OSError:
            if src.get("md5"):
                raise
        get(src["url"], dest)
        if src.get("md5"):
            if digest(dest, "md5") != stamp:
                dest.unlink()
                raise OSError("контрольная сумма MD5 не совпала, файл удалён")
        info = {"sha256": digest(dest, "sha256"), "bytes": dest.stat().st_size}
    manifest[name] = {"url": src["url"], "time": time.time(),
                      "date": time.strftime("%Y-%m-%d"), **({"stamp": stamp} if stamp else {}), **info}


def check(names: list[str], manifest: dict) -> int:
    """Ничего не скачивает. Код 1, если что-то устарело или проверить не удалось."""
    words = {"fresh": "свежий", "stale": "УСТАРЕЛ", "missing": "НЕТ", "unknown": "НЕ ПРОВЕРЕН"}
    bad = 0
    for n in names:
        found, why = state(n, manifest)
        bad += found != "fresh"
        print(f"{n:10} {words[found]:12} {why}")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Справочники для локальной сверки")
    ap.add_argument("names", nargs="*", metavar="имя", help=f"{', '.join(SOURCES)}; по умолчанию {' '.join(BASE)}")
    ap.add_argument("--list", action="store_true", help="показать источники и выйти")
    ap.add_argument("--check", action="store_true", help="сверить копии с сервером, ничего не скачивая")
    ap.add_argument("--force", action="store_true", help="скачать заново")
    a = ap.parse_args()
    if a.list:
        for n, s in SOURCES.items():
            print(f"{n:10} {s['size']:15} {s['what']}\n{'':10} {s['url']}")
        return 0
    unknown = [n for n in a.names if n not in SOURCES]
    if unknown:
        ap.error(f"неизвестно: {', '.join(unknown)}")
    path = CACHE / "manifest.json"
    manifest = json.loads(path.read_text()) if path.exists() else {}
    if a.check:
        return check(a.names or BASE + ["gwas"] * (CACHE / SOURCES["gwas"]["file"]).exists(), manifest)
    CACHE.mkdir(parents=True, exist_ok=True)
    failed = 0
    for n in a.names or BASE:
        try:
            fetch(n, a.force, manifest)
        except (OSError, subprocess.SubprocessError) as e:
            failed += 1
            print(f"{n}: не скачано — {e}", file=sys.stderr)
        path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    print(f"Каталог: {CACHE}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
