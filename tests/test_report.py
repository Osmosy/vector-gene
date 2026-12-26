"""Покрытие, итоговый отчёт и сверка готового текста. Данные синтетические."""

import json
import subprocess
import sys
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path

import synth
import check_report as check
import coverage
import report
import rules
import vgkit as vg

GENES = "gene\tarea\tcondition\tinheritance\nSYNAR\tПрочее\tболезнь один\tAR\nBRCA1\tОпухоли\tболезнь два\tAD\n"
B = synth.BLOCK + synth.SHIFT


def run(script, *args):
    return subprocess.run([sys.executable, str(synth.VECTOR / script), *map(str, args)], capture_output=True, text=True)


class Whole(unittest.TestCase):
    """Приём → сверка → покрытие → отчёт на одном синтетическом файле."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        d = cls.d = Path(cls.tmp.name)
        (d / "in.vcf").write_text(synth.chip_vcf(), encoding="utf-8")
        (d / "map.chain").write_text(synth.chain_text(), encoding="utf-8")
        # Доминантная находка переименована в BRCA1, чтобы проверить вопрос о согласии.
        (d / "clinvar.vcf").write_text(synth.clinvar_vcf().replace("SYNAD:1", "BRCA1:1")
                                       .replace("Synthetic_disease", "Synthetic_<b>disease"), encoding="utf-8")
        (d / "gencc.tsv").write_text(synth.gencc_tsv().replace("SYNAD", "BRCA1"), encoding="utf-8")
        (d / "genes.tsv").write_text(GENES, encoding="utf-8")
        v = "gene\tname\trsid\tchrom\tpos38\tref\talt\tdisease\tsource\n"
        for name, pos, ref, alt in (("carrier", 100, "G", "A"), ("altdiffers", 600, "C", "T"), ("nocall", 500, "G", "A"),
                                    ("indel", 800, "AG", "A"), ("missing", 1300, "T", "C")):
            v += f"SYNAR\t{name}\trs{pos}\t20\t{B + pos}\t{ref}\t{alt}\tболезнь\tтест\n"
        (d / "variants.tsv").write_text(v, encoding="utf-8")
        steps = [run("genotype_intake/scripts/intake.py", d / "in.vcf", "--chain", d / "map.chain", "--platform", "chip", "--out-dir", d),
                 run("local_screening/scripts/screen.py", "--genotypes", d / "genotypes.tsv.gz", "--clinvar", d / "clinvar.vcf",
                     "--gencc", d / "gencc.tsv", "--gnomad-af", d / "none", "--out-dir", d),
                 run("coverage_report/scripts/coverage.py", "--genotypes", d / "genotypes.tsv.gz", "--clinvar", d / "clinvar.vcf",
                     "--genes", d / "genes.tsv", "--variants", d / "variants.tsv", "--out-dir", d),
                 run("genome_report/scripts/report.py", "--genetic", d, "--out-dir", d / "closed"),
                 run("genome_report/scripts/report.py", "--genetic", d, "--out-dir", d / "open", "--consent-sensitive")]
        bad = [s.stderr for s in steps if s.returncode]
        if bad:
            raise AssertionError(bad)
        cls.cov = json.loads((d / "coverage.json").read_text(encoding="utf-8"))
        cls.closed = (d / "closed/REPORT.md").read_text(encoding="utf-8")
        cls.open = (d / "open/REPORT.md").read_text(encoding="utf-8")

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_four_states(self):
        self.assertEqual({v["name"]: v["kind"] for v in self.cov["variants"]},
                         {"carrier": "variant", "altdiffers": "reference", "nocall": "nocall",
                          "indel": "absent", "missing": "absent"})
        self.assertEqual(next(v for v in self.cov["variants"] if v["name"] == "indel")["genotype"], "")

    def test_gene_share(self):
        g = {x["gene"]: x for x in self.cov["genes"]}
        # SYNAR: носительство и условный ALT прочитаны; два пропуска; индел и одна точка отсутствуют.
        self.assertEqual([g["SYNAR"][k] for k in ("known", "read", "nocall", "absent")], [6, 2, 2, 2])
        self.assertEqual((g["BRCA1"]["known"], g["BRCA1"]["read"]), (2, 2))    # спорная запись не считается

    def test_sensitive_gene_is_hidden_without_consent(self):
        for text in (self.closed, (self.d / "closed/doctor.html").read_text(encoding="utf-8")):
            hint = report.consent_note(type("D", (), {"consent": False}))
            self.assertIn(hint, text.replace("&#x27;", "'"))
            self.assertNotIn("BRCA1", text.replace(hint, ""))
        self.assertIn("#### BRCA1", self.open)
        self.assertNotIn("согласие узнать", self.open)

    def test_report_states_coverage_and_asks_for_explanations(self):
        self.assertRegex(self.closed, r"Файл проверил \d+ из \d+ известных патогенных вариантов")
        self.assertIn("[ПОЯСНИТЬ: SYNAR", self.closed)
        self.assertIn("анализ всего гена", self.closed)
        self.assertIn("`pharmacogenomics` не построен", self.closed)

    def test_doctor_page_escapes_and_closes_tags(self):
        text = (self.d / "open/doctor.html").read_text(encoding="utf-8")
        self.assertNotIn("<script", text)
        stack = []

        class P(HTMLParser):
            def handle_starttag(self, tag, attrs):
                if tag not in ("meta", "br"):
                    stack.append(tag)

            def handle_endtag(self, tag):
                assert stack.pop() == tag, tag

        P().feed(text)
        self.assertEqual(stack, [])

    def test_edited_report_is_not_overwritten(self):
        r = run("genome_report/scripts/report.py", "--genetic", self.d, "--out-dir", self.d / "open")
        self.assertNotEqual(r.returncode, 0)
        self.assertIn("--force", r.stderr)

    def test_generated_report_passes_its_own_check(self):
        for name in ("REPORT.md", "doctor.html"):
            r = run("genome_report/scripts/check_report.py", self.d / "open" / name, "--genotypes", self.d / "genotypes.tsv.gz")
            left = [x for x in r.stdout.splitlines() if x.startswith("  строка") and "ПОЯСНИТЬ" not in x]
            self.assertEqual(left, [], name)


class Lists(unittest.TestCase):
    def test_reference_tables(self):
        genes = coverage.read_tsv(coverage.REFERENCES / "acmg_sf_v3.3.tsv")
        self.assertEqual((len(genes), len({g["gene"] for g in genes})), (84, 84))
        self.assertLessEqual({g["inheritance"] for g in genes}, {"AD", "AR", "XL"})
        variants = coverage.read_tsv(coverage.REFERENCES / "regional_variants.tsv")
        self.assertEqual(len({v["rsid"] for v in variants}), len(variants))
        for v in variants:
            self.assertIn(v["chrom"], vg.CHROMS)
            self.assertEqual((int(v["pos38"]), v["ref"], v["alt"]), vg.trim(int(v["pos38"]), v["ref"], v["alt"]))
            self.assertLessEqual(set(v["source"]), set("RVNO"))

    def test_drug_names(self):
        self.assertEqual(report.DRUGS["clopidogrel"], "клопидогрел")
        self.assertTrue(all(n and n.lower() != d for d, n in report.DRUGS.items() if d != "drug"))

    def test_small_frequencies_do_not_become_zero(self):
        self.assertEqual([report.pct(x) for x in (0.0004, 0.0000665, 0.274, 0)], ["0,04 %", "0,0067 %", "27,4 %", "0,0 %"])


def genos(**kw):
    out = {}
    for rsid, (alleles, ref, alt) in kw.items():
        a = list(alleles) if isinstance(alleles, str) else list(alleles)
        out[rsid] = [vg.Geno(rsid, "1", 1, ref, alt, *(a or ["", ""]), "ok" if a else "nocall", False, "1", 1)]
    return out


class Checker(unittest.TestCase):
    G = genos(rs1111=("GA", "G", "A"), rs2222=("CC", "C", "T"), rs3333=("", "C", "T"))

    def said(self, text):
        return check.check_genotypes(text, self.G)

    def test_genotypes(self):
        self.assertEqual(self.said("rs1111 A/G, rs2222 C/C"), [])
        self.assertEqual(self.said("rs1111: генотип T/C по другой цепи"), [])
        self.assertIn("в файле G/A", self.said("rs1111: генотип A/A")[0])
        self.assertIn("не прочитана", self.said("rs3333 C/C")[0])
        self.assertIn("позиции нет", self.said("rs9999 C/C")[0])
        self.assertEqual(self.said("| SYN | rs1111 | вариант | G/A |"), [])
        self.assertIn("в файле C/C", self.said("| SYN | rs2222 | вариант | C/T |")[0])

    def test_not_found_needs_a_read_position(self):
        self.assertEqual(self.said("Вариант rs2222 не найден."), [])
        self.assertIn("не прочитана", self.said("Вариант rs3333 не найден.")[0])
        self.assertEqual(self.said("rs3333 не прочитан, вывода нет"), [])

    def test_diplotypes(self):
        pgx = {"CYP2F4": {"diplotypes": ["*1/*2"], "alternatives": [], "note": ""},
               "F4": {"diplotypes": [], "alternatives": [], "note": "не прочитано"}}
        self.assertEqual(check.check_diplotypes("CYP2F4 *2/*1", pgx), [])
        self.assertIn("возможны *1/*2", check.check_diplotypes("CYP2F4: *1/*1", pgx)[0])
        self.assertIn("не определяется", check.check_diplotypes("F4 *1/*5 — промежуточный", pgx)[0])
        self.assertEqual(check.check_diplotypes("нужен отдельный тест CYP2F4 (*2/*3)", pgx), [])

    def test_promises(self):
        for text in ("Чисто", "Риска нет.", "повышенной токсичности не ожидается"):
            self.assertTrue(check.check_promises(text), text)
        for text in ("это не «риска нет»", "чисто-белый фон", "часто встречается"):
            self.assertFalse(check.check_promises(text), text)

    def test_blood_group(self):
        def problems(text, alleles):
            g = genos(rs8176719=(alleles, "T", "TC")) if alleles is not None else {}
            return check.check_blood([(1, text)], g)
        self.assertTrue(problems("Группа крови: A (не O)", ["T", "T"]))
        self.assertFalse(problems("Группа крови: O (I)", ["T", "T"]))
        self.assertFalse(problems("Группа крови: II (A)", ["T", "TC"]))
        self.assertTrue(problems("Группа крови: 0", ["TC", "TC"]))
        self.assertTrue(problems("Группа крови: B", None))

    def test_html_becomes_lines_with_numbers(self):
        text = "<style>p{}</style>\n<p>один</p><p>rs1111 <b>A/A</b></p>\n<table><tr><td>rs2222</td><td>C/T</td><td>x</td></tr></table>"
        lines = check.to_lines(text, True)
        self.assertEqual([n for n, _ in lines], [2, 2, 3])
        self.assertEqual(sum(len(self.said(x)) for _, x in lines), 2)


class SensitiveList(unittest.TestCase):
    def test_rule_text_matches_code(self):
        text = (synth.VECTOR / "interpretation_rules/SKILL.md").read_text(encoding="utf-8")
        self.assertIn("`SENSITIVE`", text)
        self.assertLessEqual({"BRCA1", "TP53", "MLH1", "APOE", "HTT", "PSEN1"}, rules.SENSITIVE)


if __name__ == "__main__":
    unittest.main()
