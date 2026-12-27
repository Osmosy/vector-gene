#!/usr/bin/env python3
"""Один запуск разбора генома: приём, сверка, покрытие, PGx, GWAS, отчёт.

    python3 scripts/decode.py ПУТЬ_К_ФАЙЛУ [--variant 1|2] [--consent-sensitive] [--force]

Скрипт ничего не спрашивает и не читает stdin. Ошибки intake/screen/report останавливают
работу; ошибки coverage/pgx/gwas становятся предупреждением, отчёт собирается без них.
Только стандартная библиотека.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import new_patient  # noqa: E402


def patient_dir() -> Path:
    return Path(os.environ.get("VECTOR_GENE_PATIENT", ROOT / "data" / "patient"))


def cache_dir() -> Path:
    return Path(os.environ.get("VECTOR_GENE_CACHE", Path.home() / ".cache" / "vector-gene"))


def run(script: Path, args: list[str], env: dict[str, str], timeout: int = 1800) -> int:
    cmd = [sys.executable, str(script), *map(str, args)]
    proc = subprocess.run(cmd, cwd=ROOT, env=env, stdin=subprocess.DEVNULL,
                          capture_output=True, text=True, timeout=timeout)
    if proc.returncode:
        msg = (proc.stderr or proc.stdout or "").strip()
        print(f"ошибка: {script.name}: {msg[-1200:]}", file=sys.stderr)
    return proc.returncode


def main() -> int:
    ap = argparse.ArgumentParser(description="Разбор генома одной командой")
    ap.add_argument("input", type=Path, help="VCF, таблица 23andMe/Genotek/AncestryDNA")
    ap.add_argument("--variant", choices=("1", "2"), default="1",
                    help="1 — просто расшифровка, 2 — с вопросами")
    ap.add_argument("--consent-sensitive", action="store_true")
    ap.add_argument("--force", action="store_true", help="перезаписать готовый REPORT.md")
    a = ap.parse_args()

    source = a.input.expanduser().resolve()
    if not source.is_file():
        print(f"ошибка: файл не найден: {source}", file=sys.stderr)
        return 2
    patient = patient_dir()
    genetic, drugs, reports = patient / "genetic", patient / "drugs", patient / "reports"

    report = reports / "REPORT.md"
    if report.exists() and not a.force:
        print(f"ошибка: {report} уже есть; добавьте --force, чтобы перезаписать", file=sys.stderr)
        return 1
    intake_path = genetic / "intake.json"
    if intake_path.is_file():
        try:
            old = json.loads(intake_path.read_text(encoding="utf-8")).get("source")
        except (OSError, json.JSONDecodeError):
            old = None
        if old and Path(str(old)).name != source.name:
            print(f"ошибка: в intake.json указан другой файл ({old}); --force это не отключает",
                  file=sys.stderr)
            return 1

    if not patient.exists():
        new_patient.create(ROOT / "data" / "patient.example", patient, a.variant)
    for d in (genetic / "raw", drugs, reports):
        d.mkdir(parents=True, exist_ok=True)
    raw = genetic / "raw" / source.name
    if not (raw.exists() and raw.samefile(source)):
        shutil.copy2(source, raw)

    env = os.environ.copy()
    env.setdefault("VECTOR_GENE_CACHE", str(cache_dir()))
    scripts = ROOT / "skills" / "vector"
    fetch = scripts / "local_screening" / "scripts" / "fetch_refs.py"
    offline = env.get("VECTOR_GENE_OFFLINE") == "1"
    if not offline:
        if run(fetch, [], env) and not (cache_dir() / "clinvar.vcf.gz").is_file():
            print("предупреждение: справочники не скачались", file=sys.stderr)
        if run(fetch, ["gwas"], env):
            print("предупреждение: каталог GWAS не скачался; раздела частых болезней не будет",
                  file=sys.stderr)

    intake = scripts / "genotype_intake" / "scripts" / "intake.py"
    args = [raw, "--out-dir", genetic]
    chain = cache_dir() / "GRCh37_to_GRCh38.chain.gz"
    if chain.is_file():
        args += ["--chain", chain]
    if run(intake, args, env):
        return 1

    screen = scripts / "local_screening" / "scripts" / "screen.py"
    if run(screen, ["--genotypes", genetic / "genotypes.tsv.gz", "--out-dir", genetic], env):
        return 1
    frequencies = scripts / "local_screening" / "scripts" / "frequencies.py"
    if run(frequencies, ["--genetic", genetic], env):
        print("предупреждение: частоты gnomAD не дозапрошены; отчёт собран по имеющимся данным",
              file=sys.stderr)

    coverage = scripts / "coverage_report" / "scripts" / "coverage.py"
    if run(coverage, ["--genotypes", genetic / "genotypes.tsv.gz", "--out-dir", genetic], env):
        print("предупреждение: покрытие не построено", file=sys.stderr)

    pgx = scripts / "pharmacogenomics" / "scripts" / "pgx.py"
    if run(pgx, ["call", "--genotypes", genetic / "genotypes.tsv.gz", "--out-dir", drugs], env):
        print("предупреждение: фармакогенетика не построена", file=sys.stderr)

    gwas = scripts / "common_disease_risk" / "scripts" / "gwas.py"
    if run(gwas, ["--genotypes", genetic / "genotypes.tsv.gz", "--out-dir", genetic], env):
        print("предупреждение: частые болезни не построены", file=sys.stderr)

    report_py = scripts / "genome_report" / "scripts" / "report.py"
    rargs = ["--genetic", genetic, "--drugs", drugs, "--out-dir", reports]
    if a.consent_sensitive:
        rargs.append("--consent-sensitive")
    if a.force:
        rargs.append("--force")
    if run(report_py, rargs, env):
        return 1

    left = report.read_text(encoding="utf-8").count("[ПОЯСНИТЬ") if report.is_file() else -1
    print(f"Осталось пояснений: {left}")
    print("Проверка отчёта:")
    print(f"uv run skills/vector/genome_report/scripts/check_report.py {report} "
          f"--genotypes {genetic / 'genotypes.tsv.gz'} --pgx {drugs / 'pgx.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
