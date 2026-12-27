"""Два варианта разбора, одна команда и защита от чужих данных."""

import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
import synth  # noqa: E402
WORKFLOW = (ROOT / "WORKFLOW.md").read_text(encoding="utf-8")


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, stdin=subprocess.DEVNULL, **kw)


def cache_files(d: Path) -> Path:
    cache = d / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    (cache / "GRCh37_to_GRCh38.chain.gz").write_text(synth.chain_text(), encoding="utf-8")
    (cache / "clinvar.vcf.gz").write_text(synth.clinvar_vcf(), encoding="utf-8")
    (cache / "gencc-submissions.tsv").write_text(synth.gencc_tsv(), encoding="utf-8")
    return cache


def decode_args(input_path: Path, patient: Path, cache: Path, *extra: str) -> list[str]:
    return [sys.executable, str(ROOT / "scripts/decode.py"), str(input_path),
            "--variant", "1", *extra]


def decode_env(patient: Path, cache: Path) -> dict[str, str]:
    env = os.environ.copy()
    env.update({"VECTOR_GENE_PATIENT": str(patient), "VECTOR_GENE_CACHE": str(cache),
                "VECTOR_GENE_OFFLINE": "1"})
    return env


class WorkflowVariants(unittest.TestCase):
    def test_workflow_has_both_variants_and_all_ten_steps(self):
        self.assertIn("## Выбор варианта", WORKFLOW)
        self.assertIn("1. Просто расшифровка", WORKFLOW)
        self.assertIn("2. С вопросами", WORKFLOW)
        steps = re.split(r"^## Шаг ", WORKFLOW, flags=re.M)[1:]
        self.assertEqual(len(steps), 10)
        for part in steps:
            self.assertIn("Вариант 1:", part, part[:80])


class NewPatientVariant(unittest.TestCase):
    def test_variant_1_skips_steps_3_and_7(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "patient"
            r = run([sys.executable, str(ROOT / "scripts/new_patient.py"), "--target", str(target),
                     "--variant", "1"])
            self.assertEqual(r.returncode, 0, r.stderr)
            text = (target / "TODO.md").read_text(encoding="utf-8")
            self.assertIn("Вариант: 1", text)
            self.assertRegex(text, r"\| 3 \| Опрос \| пропущен \|")
            self.assertRegex(text, r"\| 7 \| Углубление \| пропущен \|")


class Decode(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.input = self.dir / "synthetic.vcf"
        self.input.write_text(synth.chip_vcf(), encoding="utf-8")
        self.cache = cache_files(self.dir)
        self.patient = self.dir / "patient"
        self.env = decode_env(self.patient, self.cache)

    def tearDown(self):
        self.tmp.cleanup()

    def test_one_command_no_questions_and_no_question_marks(self):
        r = run(decode_args(self.input, self.patient, self.cache), env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr + r.stdout)
        report = (self.patient / "reports/REPORT.md").read_text(encoding="utf-8")
        doctor = (self.patient / "reports/doctor.html").read_text(encoding="utf-8")
        self.assertTrue(doctor)
        self.assertNotIn("?", r.stdout + r.stderr)
        self.assertNotIn("?", report)
        # без PharmCAT и GWAS расчёт всё равно доходит до отчёта и называет пробелы
        self.assertIn("pharmacogenomics", report)
        self.assertIn("common_disease_risk", report)

    def test_report_links_only_with_consent(self):
        r = run(decode_args(self.input, self.patient, self.cache), env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr)
        closed = (self.patient / "reports/REPORT.md").read_text(encoding="utf-8")
        closed_html = (self.patient / "reports/doctor.html").read_text(encoding="utf-8")
        for name in ("screening.md", "coverage.md"):
            self.assertNotIn(name, closed)
            self.assertNotIn(name, closed_html)
        r = run(decode_args(self.input, self.patient, self.cache, "--consent-sensitive", "--force"),
                env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr)
        opened = (self.patient / "reports/REPORT.md").read_text(encoding="utf-8")
        self.assertIn("screening.md", opened)
        self.assertIn("coverage.md", opened)

    def test_existing_report_is_not_touched_without_force(self):
        r = run(decode_args(self.input, self.patient, self.cache), env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr)
        report = self.patient / "reports/REPORT.md"
        report.write_text("правка человека", encoding="utf-8")
        genetic = self.patient / "genetic"
        before = {p.name for p in genetic.iterdir() if p.is_file()}
        r = run(decode_args(self.input, self.patient, self.cache), env=self.env, cwd=ROOT)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--force", r.stderr)
        self.assertEqual(report.read_text(encoding="utf-8"), "правка человека")
        self.assertEqual(before, {p.name for p in genetic.iterdir() if p.is_file()})

    def test_other_source_is_refused_even_with_force(self):
        self.patient.mkdir()
        (self.patient / "genetic").mkdir()
        (self.patient / "reports").mkdir()
        (self.patient / "genetic/intake.json").write_text('{"source": "other.vcf"}', encoding="utf-8")
        r = run(decode_args(self.input, self.patient, self.cache, "--force"), env=self.env, cwd=ROOT)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("другой файл", r.stderr)
        self.assertFalse((self.patient / "reports/REPORT.md").exists())

    def decode(self, *extra):
        r = run(decode_args(self.input, self.patient, self.cache, *extra), env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr + r.stdout)
        return r, (self.patient / "reports/REPORT.md").read_text(encoding="utf-8")

    def test_no_statement_is_said_and_not_asked(self):
        r, report = self.decode()
        self.assertIn("## Сверка с личным кабинетом\n\nВыписки из личного кабинета лаборатории нет", report)
        self.assertIn("выписки нет", r.stdout)
        self.assertNotIn("?", r.stdout + r.stderr)

    def test_statement_is_always_compared(self):
        lab = self.dir / "кабинет.txt"
        lab.write_text("Питание. 1 высокий риск\nВымышленная хворь. Риск 2%\n", encoding="utf-8")
        r, report = self.decode("--lab", str(lab))
        self.assertTrue((self.patient / "reports/lab.txt").is_file())
        self.assertIn("Пунктов 1:", report)
        self.assertIn("противоречит сам себе", report)
        self.assertIn("разобрать вручную 1", r.stdout)
        self.assertIn("Сверка с личным кабинетом", (self.patient / "reports/doctor.html").read_text(encoding="utf-8"))
        # Без --lab файл из каталога берётся сам, а чужую выписку поверх не кладут.
        self.decode("--force")
        lab.write_text("Другой отчёт", encoding="utf-8")
        r = run(decode_args(self.input, self.patient, self.cache, "--force", "--lab", str(lab)), env=self.env, cwd=ROOT)
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("другая выписка", r.stderr)

    def test_unreadable_statement_is_visible_in_the_report(self):
        (self.patient / "reports").mkdir(parents=True)
        (self.patient / "genetic").mkdir()
        (self.patient / "reports/lab.jpg").write_bytes(b"scan")
        r, report = self.decode()
        self.assertIn("**Сверка не сделана:**", report)
        self.assertIn("не сделана", r.stderr)

    def test_hidden_genes_do_not_leak_through_the_comparison(self):
        lab = self.dir / "lab.txt"
        lab.write_text("Наследственный рак молочной железы. Высокий риск\n", encoding="utf-8")
        self.decode("--lab", str(lab), "--consent-sensitive")
        reports = self.patient / "reports"
        r = run([sys.executable, str(ROOT / "skills/vector/genome_report/scripts/report.py"), "--genetic",
                 str(self.patient / "genetic"), "--out-dir", str(reports), "--force"], env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("с согласием на скрытые гены", (reports / "REPORT.md").read_text(encoding="utf-8"))

    def test_update_lab_keeps_explanations(self):
        self.decode()
        reports = self.patient / "reports"
        target = reports / "REPORT.md"
        target.write_text(target.read_text(encoding="utf-8") + "\nпояснение агента\n", encoding="utf-8")
        scripts = ROOT / "skills/vector"
        (reports / "lab.txt").write_text("Вымышленная хворь\n", encoding="utf-8")
        check = [sys.executable, str(scripts / "genome_report/scripts/check_report.py"), str(target), "--genotypes",
                 str(self.patient / "genetic/genotypes.tsv.gz")]
        common = ["--genetic", str(self.patient / "genetic"), "--out-dir", str(reports)]
        for cmd in (["lab_report_check/scripts/lab_check.py", str(reports / "lab.txt"), *common],
                    ["genome_report/scripts/report.py", *common, "--update-lab"]):
            r = run([sys.executable, str(scripts / cmd[0]), *cmd[1:]], env=self.env, cwd=ROOT)
            self.assertEqual(r.returncode, 0, r.stderr)
        text = target.read_text(encoding="utf-8")
        self.assertIn("пояснение агента", text)
        self.assertEqual(text.count("## Сверка с личным кабинетом"), 1)
        self.assertIn("«Вымышленная хворь» (п. 1)", text)
        self.assertIn("неразобранные пункты", run(check, env=self.env, cwd=ROOT).stdout)
        # Старый отчёт, где раздела ещё не было.
        target.write_text("# Отчёт\n\nТекст без раздела.\n", encoding="utf-8")
        self.assertIn("рядом лежит lab.txt", run(check, env=self.env, cwd=ROOT).stdout)

    def test_low_call_rate_warning_is_first(self):
        self.patient.mkdir()
        (self.patient / "genetic").mkdir()
        (self.patient / "reports").mkdir()
        (self.patient / "genetic/intake.json").write_text(synth_intake(0.90), encoding="utf-8")
        (self.patient / "genetic/screening.json").write_text(synth_screening(), encoding="utf-8")
        r = run([sys.executable, str(ROOT / "skills/vector/genome_report/scripts/report.py"),
                 "--genetic", str(self.patient / "genetic"), "--out-dir", str(self.patient / "reports")],
                env=self.env, cwd=ROOT)
        self.assertEqual(r.returncode, 0, r.stderr)
        lines = (self.patient / "reports/REPORT.md").read_text(encoding="utf-8").splitlines()
        self.assertTrue(lines[0].startswith("> **Файл прочитан плохо: 90,0 %."), lines[:2])
        html = (self.patient / "reports/doctor.html").read_text(encoding="utf-8")
        self.assertLess(html.find("Файл прочитан плохо"), html.find("<h1>"))


def synth_intake(call_rate: float) -> str:
    import json
    return json.dumps({"source": "synthetic.vcf", "platform": "chip", "build": "GRCh37", "total": 10,
                       "call_rate": call_rate, "sex": {"verdict": "XY"}, "notes": []})


def synth_screening() -> str:
    import json
    return json.dumps({"clinvar": {"fileDate": "2026-01-01"}, "findings": [], "stats": {}})


if __name__ == "__main__":
    unittest.main()
