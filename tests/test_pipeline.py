"""Сквозной прогон: синтетический файл чипа → приём → сверка с синтетическим ClinVar."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import synth


def run(script, *args):
    return subprocess.run([sys.executable, str(synth.VECTOR / script), *map(str, args)],
                          capture_output=True, text=True)


class Pipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.dir = Path(cls.tmp.name)
        (d / "in.vcf").write_text(synth.chip_vcf(), encoding="utf-8")
        (d / "map.chain").write_text(synth.chain_text(), encoding="utf-8")
        (d / "clinvar.vcf").write_text(synth.clinvar_vcf(), encoding="utf-8")
        (d / "gencc.tsv").write_text(synth.gencc_tsv(), encoding="utf-8")
        cls.intake = run("genotype_intake/scripts/intake.py", d / "in.vcf", "--chain", d / "map.chain",
                         "--platform", "chip", "--out-dir", d)
        cls.screen = run("local_screening/scripts/screen.py", "--genotypes", d / "genotypes.tsv.gz",
                         "--clinvar", d / "clinvar.vcf", "--gencc", d / "gencc.tsv",
                         "--gnomad-af", d / "none", "--out-dir", d)
        if cls.intake.returncode or cls.screen.returncode:
            raise AssertionError(cls.intake.stderr + cls.screen.stderr)
        cls.report = json.loads((d / "intake.json").read_text(encoding="utf-8"))
        cls.result = json.loads((d / "screening.json").read_text(encoding="utf-8"))
        cls.hits = {h["id"]: h for h in cls.result["findings"]}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_intake_report(self):
        self.assertEqual(self.report["build"], "GRCh37")
        self.assertEqual(self.report["mt"]["reference"], "NC_001807")
        self.assertEqual(self.report["lift"]["failed"], 1)
        self.assertEqual(self.report["sex"]["verdict"], "undetermined")

    def test_mt_shift_is_not_a_mutation(self):
        """Позиция 12706 старой последовательности — это rCRS 12705, находки быть не должно."""
        self.assertNotIn("16", self.hits)

    def test_tiers(self):
        want = {"1": "carrier", "2": "matches", "3": "conflicting", "4": "matches", "7": "matches",
                "9": "check", "10": "check", "11": "common", "15": "carrier"}
        self.assertEqual({k: v["tier"] for k, v in self.hits.items()}, want)

    def test_unread_is_not_reference(self):
        s = self.result["stats"]
        self.assertEqual(s["nocall"], 2)                  # ./. и запись с LowQual
        self.assertEqual(s["reference_alt_differs"], 1)   # условный ALT чипа
        self.assertEqual(s["not_tested"], 1)              # SNV на месте делеции
        self.assertEqual(s["absent"], 2)                  # нет в файле и мт 12706

    def test_report_states_coverage(self):
        text = (self.dir / "screening.md").read_text(encoding="utf-8")
        self.assertIn("«не найдено» ничего не значит", text)

    def test_rcrs_file_does_show_real_mt_variant(self):
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            (t / "in.vcf").write_text(synth.chip_vcf(yoruba_mt=False), encoding="utf-8")
            a = run("genotype_intake/scripts/intake.py", t / "in.vcf", "--chain", self.dir / "map.chain",
                    "--platform", "chip", "--out-dir", t)
            b = run("local_screening/scripts/screen.py", "--genotypes", t / "genotypes.tsv.gz",
                    "--clinvar", self.dir / "clinvar.vcf", "--gencc", self.dir / "gencc.tsv",
                    "--gnomad-af", t / "none", "--out-dir", t)
            self.assertEqual((a.returncode, b.returncode), (0, 0), a.stderr + b.stderr)
            ids = {h["id"]: h["tier"] for h in json.loads((t / "screening.json").read_text())["findings"]}
            self.assertEqual(ids.get("16"), "check")

    def test_grch37_without_chain_is_refused(self):
        r = run("genotype_intake/scripts/intake.py", self.dir / "in.vcf", "--out-dir", self.dir / "x")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--chain", r.stderr)


if __name__ == "__main__":
    unittest.main()
