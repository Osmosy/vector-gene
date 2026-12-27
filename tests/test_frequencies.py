"""Частота gnomAD: ложные находки уходят в частые маркеры, база недоступна — не вывод."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "skills/vector/local_screening/scripts"))
sys.path.insert(0, str(ROOT / "skills/vector/genome_report/scripts"))
import synth  # noqa: E402
import frequencies  # noqa: E402
import check_report  # noqa: E402


def finding(gene, rsid, chrom, pos, ref, alt, clnsig, revstat, conf="", moi=None, copies=1, **kw):
    d = {"id": kw.get("id", "1"), "gene": gene, "rsid": rsid, "file_id": kw.get("file_id", rsid),
         "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "clnsig": clnsig, "revstat": revstat,
         "conf": conf, "hgvs": f"{gene} test", "disease": "Synthetic_disease", "mondo": [],
         "copies": copies, "n_alleles": 2, "af": None, "af_source": None, "stars": 0,
         "status": "variant", "genotype": "G/A", "consequence": "test"}
    if moi:
        d["moi"] = moi
    return d


class FrequencyEnrichment(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        data = {
            "clinvar": {"fileDate": "2026-01-01"},
            "sample": {"source": "synthetic.vcf", "platform": "chip", "sex": "XY"},
            "stats": {},
            "findings": [
                finding("NR2E3", "", "15", 71813592, "AC", "A", "Conflicting_classifications_of_pathogenicity",
                        "criteria_provided,_conflicting_classifications", "Pathogenic_(1)|Benign_(2)", ["AR"], 2),
                finding("PTCSC2", "", "9", 97793827, "A", "G", "Established_risk_allele",
                        "criteria_provided,_single_submitter", "", []),
                finding("OTOF", "rs80356593", "2", 26477210, "G", "A", "Pathogenic",
                        "reviewed_by_expert_panel", "", ["AR"]),
                finding("SERPINA1", "rs28931570", "14", 94383051, "G", "A", "Pathogenic",
                        "criteria_provided,_multiple_submitters,_no_conflicts", "", ["AR"]),
            ],
        }
        self.path = self.dir / "screening.json"
        self.path.write_text(json.dumps(data), encoding="utf-8")
        self.genotypes = self.dir / "genotypes.tsv.gz"
        synth.genotype_table(self.genotypes, [])
        self.intake = self.dir / "intake.json"
        self.intake.write_text(json.dumps({"source": "synthetic.vcf", "platform": "chip", "build": "GRCh37",
                                           "total": 4, "call_rate": 1.0, "sex": {"verdict": "XY"},
                                           "notes": []}), encoding="utf-8")
        (self.dir / "gencc.tsv").write_text(
            "gene_symbol\tdisease_curie\tclassification_title\tmoi_title\n"
            "OTOF\tMONDO:1\tDefinitive\tAutosomal recessive\n"
            "SERPINA1\tMONDO:1\tDefinitive\tAutosomal recessive\n", encoding="utf-8")

    def tearDown(self):
        self.tmp.cleanup()

    def run_enrich(self, values):
        def lookup(h):
            return values.get(h["gene"])
        data = frequencies.enrich(self.path, self.genotypes, self.dir / "gencc.tsv", lookup=lookup)
        by = {h["gene"]: h for h in data["findings"]}
        return data, by

    def test_frequency_moves_common_and_marks_unchecked(self):
        data, by = self.run_enrich({"NR2E3": 1.0, "PTCSC2": 0.33, "OTOF": 0.0005})
        self.assertEqual(by["NR2E3"]["tier"], "common")
        self.assertEqual(by["PTCSC2"]["tier"], "common")
        self.assertIn("особенность эталонной сборки", " ".join(by["NR2E3"]["why"]))
        self.assertEqual(by["OTOF"]["tier"], "carrier")
        self.assertEqual(by["OTOF"]["af"], 0.0005)
        self.assertEqual(by["OTOF"]["af_source"], "gnomAD")
        self.assertEqual(by["SERPINA1"]["tier"], "unchecked")
        self.assertEqual(by["SERPINA1"]["rsid"], "rs28931570")
        md = (self.dir / "screening.md").read_text(encoding="utf-8")
        self.assertIn("Частые маркеры", md)
        self.assertIn("Частота не проверена, вывода нет", md)
        self.assertIn("SERPINA1", md.split("Частота не проверена")[1])

    def test_report_and_doctor_omit_common_and_unchecked(self):
        self.run_enrich({"NR2E3": 1.0, "PTCSC2": 0.33, "OTOF": 0.0005})
        r = subprocess.run([sys.executable, str(ROOT / "skills/vector/genome_report/scripts/report.py"),
                            "--genetic", str(self.dir), "--out-dir", str(self.dir / "reports")],
                           capture_output=True, text=True, stdin=subprocess.DEVNULL)
        self.assertEqual(r.returncode, 0, r.stderr)
        md = (self.dir / "reports/REPORT.md").read_text(encoding="utf-8")
        html = (self.dir / "reports/doctor.html").read_text(encoding="utf-8")
        for gene in ("NR2E3", "PTCSC2", "SERPINA1"):
            self.assertNotIn(gene, md)
            self.assertNotIn(gene, html)
        self.assertIn("OTOF", md)

    def test_check_report_finds_unfinished_frequency_line(self):
        self.assertTrue(check_report.check_frequency("Частота не найдена: посмотреть в gnomAD."))
        self.assertFalse(check_report.check_frequency("Частота 0,04 %"))


if __name__ == "__main__":
    unittest.main()
