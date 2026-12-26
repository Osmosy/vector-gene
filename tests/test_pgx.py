"""Выбор диплотипа на вымышленном гене. Сверка с самим PharmCAT — test_pgx_pharmcat.py."""

import json
import tempfile
import unittest
from pathlib import Path

import synth  # noqa: F401  (пути к модулям)
import pgx
import vgkit as vg

VARIANTS = [("rs1", 100, "G", "A"), ("rs2", 200, "C", "T"), ("rs3", 300, "A", "G"), ("rs4", 400, "T", "TA")]
ALLELES = {"*1": ("G", "C", "A", "T"), "*2": ("A", None, "R", None), "*3": (None, "T", None, None),
           "*4": ("A", "T", None, None), "*5": (None, None, None, "TA")}
FUNCTION = {"*1": "Normal function", "*2": "No function", "*3": "Decreased function",
            "*4": "No function", "*5": "No function"}


def tables(tmp: Path) -> pgx.Tables:
    base = tmp / pgx.RESOURCES
    for d in ("definition/alleles", "phenotype", "reporter"):
        (base / d).mkdir(parents=True)
    (base / "definition/alleles/SYNX_translation.json").write_text(json.dumps({
        "gene": "SYNX", "version": "test", "genomeBuild": "GRCh38.p14",
        "variants": [{"chromosome": "chr1", "position": p, "rsid": r, "chromosomeHgvsName": r,
                      "ref": a, "alts": [b]} for r, p, a, b in VARIANTS],
        "namedAlleles": [{"name": n, "alleles": list(c), "reference": n == "*1", "numPartials": 0}
                         for n, c in ALLELES.items()]}))
    (base / "definition/alleles/exemptions.json").write_text(json.dumps(
        {"SYNX": {"amp1Alleles": ["*2", "*3"], "amp1Positions": [100, 200]}}))
    dip = [{"diplotypekey": {"*1": 2}, "generesult": "Normal Metabolizer", "lookupkey": "Normal Metabolizer"},
           {"diplotypekey": {"*1": 1, "*2": 1}, "generesult": "Intermediate Metabolizer",
            "lookupkey": "Intermediate Metabolizer"}]
    (base / "phenotype/SYNX.json").write_text(json.dumps(
        {"gene": "SYNX", "haplotypes": FUNCTION, "diplotypes": dip}))
    (base / "reporter/prescribing_guidance.json").write_text(json.dumps({"guidelines": [
        {"guideline": {"id": "PA1", "source": src, "relatedChemicals": [{"name": "syndrug"}]},
         "recommendations": [{"lookupKey": [{"SYNX": "Intermediate Metabolizer"}], "dosingInformation": change}]}
        for src, change in (("CPIC", True), ("DPWG", False), ("FDA", True))]}))
    return pgx.Tables(tmp)


class Diplotypes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.t = tables(Path(cls.tmp.name))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def call(self, **calls):
        by_pos = {}
        for r, p, ref, alt in VARIANTS:
            gt = calls.get(r, ref + "/" + ref)
            if gt is None:
                continue
            state = "nocall" if gt == "./." else "ok"
            a = ["", ""] if state == "nocall" else gt.split("/")
            by_pos["1", p] = [vg.Geno(r, "1", p, ref, alt, *a, state, False, "1", p)]
        return pgx.call_gene("SYNX", self.t, *pgx.split_state("SYNX", self.t, by_pos))

    def test_reference(self):
        r = self.call()
        self.assertEqual((r["diplotypes"], r["phenotypes"], r["provisional"]),
                         (["*1/*1"], ["Normal Metabolizer"], False))

    def test_empty_cell_means_reference(self):
        """У *3 пустая ячейка rs1 — это эталон G, поэтому A/A и T/T не могут быть *3/*3."""
        self.assertEqual(self.call(rs1="A/A", rs2="T/T")["diplotypes"], ["*4/*4"])

    def test_drug_genes_ignore_other_sources(self):
        self.assertEqual(pgx.drug_genes(self.t.guidelines), {"syndrug": ["SYNX"]})
        fda = [g for g in self.t.guidelines if g["guideline"]["source"] == "FDA"]
        self.assertEqual(pgx.drug_genes(fda), {})

    def test_unphased_alternatives_are_listed(self):
        r = self.call(rs1="G/A", rs2="C/T")
        self.assertEqual(r["diplotypes"], ["*1/*4"])
        self.assertIn("*2/*3", r["alternatives"])

    def test_wobble_accepts_both_bases(self):
        self.assertEqual(self.call(rs1="A/A", rs3="A/G")["diplotypes"], ["*2/*2"])

    def test_unread_tier1_position_makes_normal_provisional(self):
        for gt in ("./.", None):
            r = self.call(rs2=gt)
            self.assertEqual(r["diplotypes"], ["*1/*1"])
            self.assertTrue(r["provisional"])
            self.assertEqual([t["allele"] for t in r["tier1_missing"]], ["*3"])
            self.assertIn("только по прочитанным", pgx.phenotype_text(r))

    def test_indel(self):
        self.assertEqual(self.call(rs4="T/TA")["diplotypes"], ["*1/*5"])

    def test_drugs_only_from_cpic_and_dpwg_that_change_treatment(self):
        r = self.call(rs1="G/A")
        self.assertEqual([(d["drug"], d["source"]) for d in r["drugs"]], [("syndrug", "CPIC")])
        self.assertEqual(self.call()["drugs"], [])

    def test_nothing_read(self):
        r = self.call(rs1=None, rs2=None, rs3=None, rs4=None)
        self.assertEqual((r["diplotypes"], r["note"]), ([], "ни одна позиция не прочитана"))

    def test_report_renders_for_every_state(self):
        empty = self.call(rs1=None, rs2=None, rs3=None, rs4=None)
        rows = [self.call(), self.call(rs1="G/A"), self.call(rs2=None), empty, {**empty, "gene": "DPYD"}]
        text = pgx.to_markdown(rows, {"source": "synthetic", "platform": "chip"}, "test")
        self.assertIn("syndrug (CPIC)", text)
        self.assertIn("Не проверены важные аллели", text)


if __name__ == "__main__":
    unittest.main()
