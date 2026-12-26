# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Локальная импутация файла чипа программой Beagle. Генотипы машину не покидают.

  uv run impute.py fetch                   # показать, что и какого объёма нужно скачать
  uv run impute.py fetch --yes             # скачать Beagle, карты и панель: десятки гигабайт
  uv run impute.py prepare --genotypes …/genotypes.tsv.gz --work-dir data/patient/genetic/imputed
  uv run impute.py run --work-dir data/patient/genetic/imputed     # нужна Java, часы работы

prepare заменяет условные ALT чипа настоящими: Beagle сравнивает REF и ALT с панелью и молча
отбрасывает несовпавшие строки, то есть почти все точки, где у человека эталон.
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve()
for sub in ("_lib", "local_screening/scripts"):
    sys.path.insert(0, str(HERE.parents[2] / sub))
import vgkit as vg  # noqa: E402
from fetch_refs import get  # noqa: E402
from pgs import PANEL  # noqa: E402
from screen import CACHE  # noqa: E402

JAR = "beagle.27Feb25.75f.jar"
JAR_URL = f"https://faculty.washington.edu/browning/beagle/{JAR}"
MAPS_URL = "https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip"
CHROMS = [str(i) for i in range(1, 23)]
MIN_MARKERS = 1000      # меньше на хромосому — импутация бессмысленна


# ---------- загрузка ----------

def size_of(url: str) -> int | None:
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "vector-gene/2.2"})
        with urllib.request.urlopen(req, timeout=60) as r:
            return int(r.headers.get("Content-Length") or 0) or None
    except OSError:
        return None


def unpack_maps(archive: Path, dest: Path) -> int:
    """Карты записаны без префикса chr, а в панели он есть: Beagle требует одинаковых имён."""
    n = 0
    with zipfile.ZipFile(archive) as z:
        for chrom in CHROMS:
            name = next((x for x in z.namelist() if x.rsplit("/", 1)[-1] == f"plink.chr{chrom}.GRCh38.map"), None)
            if name is None:
                raise vg.InputError(f"{archive}: нет карты хромосомы {chrom}")
            lines = z.read(name).decode().splitlines()
            (dest / f"chr{chrom}.map").write_text(
                "".join((x if x.startswith("chr") else "chr" + x) + "\n" for x in lines if x.strip()))
            n += 1
    return n


def cmd_fetch(a) -> int:
    root = Path(a.cache)
    todo = [(JAR_URL, root / JAR), (MAPS_URL, root / "plink.GRCh38.map.zip")]
    todo += [(PANEL.format(chrom=c), root / "panel" / f"chr{c}.vcf.gz") for c in CHROMS]
    todo = [(u, p) for u, p in todo if not p.exists()]
    if not todo:
        print("Всё уже скачано.")
    elif not a.yes:
        sizes = [size_of(u) for u, _ in todo]
        for (u, _), s in zip(todo, sizes):
            print(f"{'?' if s is None else f'{s / 1e9:.2f}':>7} ГБ  {u}")
        known = sum(s for s in sizes if s)
        print(f"Всего файлов {len(todo)}, известный объём {known / 1e9:.1f} ГБ. Скачать: impute.py fetch --yes")
        return 0
    for url, path in todo:
        path.parent.mkdir(parents=True, exist_ok=True)
        print(url)
        get(url, path)
    if not (root / "maps" / "chr22.map").is_file():
        (root / "maps").mkdir(parents=True, exist_ok=True)
        unpack_maps(root / "plink.GRCh38.map.zip", root / "maps")
    print(f"Каталог: {root}")
    return 0


# ---------- подготовка ----------

def load_markers(path) -> tuple[dict, dict[str, dict[int, vg.Geno]]]:
    meta, rows = vg.read_table(path)
    out: dict[str, dict[int, vg.Geno]] = defaultdict(dict)
    for g in rows:
        if (g.chrom38 in vg.AUTOSOMES and g.pos38 and g.state == "ok" and len(g.ref) <= 1
                and len(g.alleles) == 2 and all(len(x) == 1 for x in g.alleles)):
            out[g.chrom38].setdefault(g.pos38, g)
    return meta, out


def choose(g: vg.Geno, sites: list[tuple[str, str, float]]) -> tuple[str, str, str] | None:
    """(REF, ALT, генотип) по известным в этой точке вариантам или None, если они не подходят."""
    if g.ref:
        sites = [s for s in sites if s[0] == g.ref]
    if not sites:
        return None
    ref = sites[0][0]
    other = {a for a in g.alleles if a != ref}
    if len(other) > 1:
        return None
    if other:
        alt = other.pop()
        if alt not in {s[1] for s in sites}:
            return None
    else:
        alt = max(sites, key=lambda s: s[2])[1]
    return ref, alt, "/".join(sorted("0" if a == ref else "1" for a in g.alleles))


def read_sites(path, markers: dict) -> dict:
    """Одиночные замены в точках чипа из VCF с частотами (набор gnomAD из fetch_refs.py)."""
    out = defaultdict(list)
    with vg.open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            chrom, pos = vg.norm_chrom(f[0]), int(f[1])
            if pos not in markers.get(chrom, ()) or len(f[3]) != 1:
                continue
            info = dict(x.split("=", 1) for x in f[7].strip().split(";") if "=" in x)
            alts, freqs = f[4].split(","), info.get("AF", "").split(",")
            for i, alt in enumerate(alts):
                if len(alt) == 1 and alt in "ACGT":
                    try:
                        af = float(freqs[i])
                    except (IndexError, ValueError):
                        af = 0.0
                    out[chrom, pos].append((f[3], alt, af))
    return out


def cmd_prepare(a) -> int:
    if not Path(a.sites).is_file():
        raise vg.InputError(f"нет {a.sites}: сначала fetch_refs.py gnomad-af")
    meta, markers = load_markers(a.genotypes)
    if meta.get("platform") != "chip":
        raise vg.InputError("импутация нужна файлу чипа; в файле секвенирования варианты уже прочитаны")
    print("Читаю список известных вариантов, это занимает несколько минут…", file=sys.stderr)
    sites = read_sites(a.sites, markers)
    work = Path(a.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    stats = Counter()
    prefix = "" if a.no_chr else "chr"
    for chrom in CHROMS:
        rows = []
        for pos, g in sorted(markers.get(chrom, {}).items()):
            pick = choose(g, sites.get((chrom, pos), []))
            stats["kept" if pick else "dropped"] += 1
            if pick:
                rows.append(f"{prefix}{chrom}\t{pos}\t{g.id or '.'}\t{pick[0]}\t{pick[1]}\t.\tPASS\t.\tGT\t{pick[2]}\n")
        if len(rows) < a.min_markers:
            raise vg.InputError(f"хромосома {chrom}: осталось {len(rows)} точек, для импутации этого мало")
        with gzip.open(work / f"target.chr{chrom}.vcf.gz", "wt", encoding="utf-8", newline="\n") as fh:
            fh.write(f"##fileformat=VCFv4.2\n##contig=<ID={prefix}{chrom}>\n"
                     '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
            fh.writelines(rows)
    print(f"Точек для импутации {stats['kept']}, отброшено {stats['dropped']} (нет в списке или другие аллели)")
    print(f"Записано: {work}/target.chr1–22.vcf.gz")
    return 0


# ---------- запуск ----------

def command(a, chrom: str) -> list[str]:
    root, work = Path(a.cache), Path(a.work_dir)
    # ap=true: pgs.py нужны вероятности аллелей, без них нельзя оценить ошибку импутации.
    return ["java", f"-Xmx{a.memory}g", "-jar", str(root / JAR), f"gt={work / f'target.chr{chrom}.vcf.gz'}",
            f"ref={root / 'panel' / f'chr{chrom}.vcf.gz'}", f"map={root / 'maps' / f'chr{chrom}.map'}",
            f"out={work / f'chr{chrom}'}", "ap=true", f"nthreads={a.threads}"]


def cmd_run(a) -> int:
    root, work = Path(a.cache), Path(a.work_dir)
    for chrom in a.chrom or CHROMS:
        done = work / f"chr{chrom}.vcf.gz"
        cmd = command(a, chrom)
        if a.dry_run:
            print(" ".join(cmd))
            continue
        if done.is_file() and (work / f"chr{chrom}.done").is_file():
            print(f"chr{chrom}: уже готово")
            continue
        need = [root / JAR, root / "panel" / f"chr{chrom}.vcf.gz", root / "maps" / f"chr{chrom}.map",
                work / f"target.chr{chrom}.vcf.gz"]
        missing = [str(p) for p in need if not p.is_file()]
        if missing or not shutil.which("java"):
            raise vg.InputError("не хватает: " + ", ".join(missing or ["java"]))
        print(f"chr{chrom}…", flush=True)
        if subprocess.run(cmd).returncode:
            raise vg.InputError(f"Beagle завершился с ошибкой на хромосоме {chrom}, см. {work}/chr{chrom}.log")
        # Прерванный Beagle оставляет неполный файл, поэтому готовность отмечается отдельно.
        (work / f"chr{chrom}.done").touch()
    if not a.dry_run:
        print(f"Дальше: pgs.py score --imputed '{work}/chr{{chrom}}.vcf.gz'")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Локальная импутация чипа")
    ap.add_argument("--cache", default=CACHE / "imputation", help="Beagle, карты и панель")
    sub = ap.add_subparsers(dest="command", required=True)
    f = sub.add_parser("fetch", help="показать объём или скачать")
    f.add_argument("--yes", action="store_true", help="скачать; без ключа только показать")
    p = sub.add_parser("prepare", help="файлы для Beagle")
    p.add_argument("--genotypes", required=True)
    p.add_argument("--sites", default=CACHE / "af-only-gnomad.hg38.vcf.gz", help="VCF со списком вариантов")
    p.add_argument("--work-dir", required=True)
    p.add_argument("--no-chr", action="store_true", help="если в панели хромосомы без префикса chr")
    p.add_argument("--min-markers", type=int, default=MIN_MARKERS, help=argparse.SUPPRESS)
    r = sub.add_parser("run", help="запустить Beagle")
    r.add_argument("--work-dir", required=True)
    r.add_argument("--chrom", nargs="*", choices=CHROMS)
    r.add_argument("--memory", type=int, default=16, help="память Java, ГБ")
    r.add_argument("--threads", type=int, default=4)
    r.add_argument("--dry-run", action="store_true", help="показать команды и выйти")
    a = ap.parse_args()
    return {"fetch": cmd_fetch, "prepare": cmd_prepare, "run": cmd_run}[a.command](a)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (vg.InputError, OSError, zipfile.BadZipFile) as e:
        sys.exit(f"ошибка: {e}")
