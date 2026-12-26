"""Частые болезни: направление эффекта, полигенные оценки, чтение панели по частям, импутация."""

import gzip
import io
import json
import random
import re
import tempfile
import threading
import unittest
import zipfile
from contextlib import redirect_stdout
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import synth
import gwas
import impute
import pgs
import tabix
import vgkit as vg


class Direction(unittest.TestCase):
    def copies(self, named, alleles, ref="", reported=()):
        return gwas.allele_copies(named, list(alleles), ref, set(reported))[0]

    def test_plain(self):
        self.assertEqual(self.copies("A", "AG", "G"), 1)
        self.assertEqual(self.copies("A", "GG", "A"), 0)    # эталон сам несёт аллель риска, а у человека его нет
        self.assertEqual(self.copies("T", "CC", "C"), 0)

    def test_reverse_strand_is_recognised_from_two_alleles(self):
        self.assertEqual(self.copies("T", "AG", "G"), 1)
        self.assertEqual(self.copies("C", "GG", "A"), 2)

    def test_ambiguous_is_not_guessed(self):
        self.assertIsNone(self.copies("A", "AT", "A"))           # замена A/T
        self.assertIsNone(self.copies("G", "CC", "C"))           # виден один аллель, комплементарный названному
        self.assertIsNone(self.copies("C", "CC", "C", {"G"}))    # другая работа называла для точки G
        self.assertIsNone(self.copies("A", "CG", "C"))           # аллели не совпали


class Gwas(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        r = synth.gwas_row
        cls.rows = [
            r("rs101", "A", 1_000_000, "1.30", p="1E-50"), r("rs102", "T", 1_100_000, "1.90", p="1E-20"),  # один локус
            r("rs103", "C", 3_000_000, "0.80", raf="0.7"),                       # защитный аллель
            r("rs104", "G", 5_000_000, "0.05", ci="[0.04-0.06] unit decrease"),  # бета: только направление
            r("rs105", "A", 7_000_000, "1.20", p="1E-5"),                        # незначимо
            r("rs106", "A", 9_000_000, "1.20", sample="5,000 Japanese ancestry cases"),
            r("rs107", "A", 11_000_000, "1.20"),                                 # не прочитан
            r("rs429358", "C", 13_000_000, "1.20"),                              # APOE
        ]
        with zipfile.ZipFile(cls.d / "c.zip", "w") as z:
            z.writestr("assoc.tsv", synth.GWAS_HEAD + "".join(cls.rows))
        synth.genotype_table(cls.d / "g.tsv.gz", [
            ("rs101", "20", 1_000_000, "G", "A", "G", "A", "ok"), ("rs102", "20", 1_100_000, "T", "C", "T", "T", "ok"),
            ("rs103", "20", 3_000_000, "C", "T", "C", "C", "ok"), ("rs104", "20", 5_000_000, "G", "A", "A", "A", "ok"),
            ("rs105", "20", 7_000_000, "A", "G", "A", "A", "ok"), ("rs106", "20", 9_000_000, "A", "G", "A", "A", "ok"),
            ("rs107", "20", 11_000_000, "A", "G", "", "", "nocall"), ("rs429358", "20", 13_000_000, "T", "C", "C", "C", "ok")])

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_summary(self):
        traits = {"MONDO_0005148": {}}
        signals = gwas.load_signals(self.d / "c.zip", traits, "European")["MONDO_0005148"]
        _, rows = vg.read_table(self.d / "g.tsv.gz")
        r = gwas.summarize(signals, {(g.chrom38, g.pos38): g for g in rows if g.state == "ok"})
        got = {s["rsid"]: (s["risk_allele"], s["copies"]) for s in r["signals"]}
        self.assertEqual(got, {"rs101": ("A", 1), "rs103": ("не C", 0), "rs104": ("не G", 2)})
        self.assertEqual((r["loci"], r["read"], r["risk_copies"], r["risk_max"]), (4, 3, 3, 6))
        self.assertIsNone(next(s for s in r["signals"] if s["rsid"] == "rs104")["or"])

    def test_old_build_is_refused(self):
        p = self.d / "old.tsv"
        p.write_text(synth.GWAS_HEAD + synth.gwas_row("rs7903146", "T", 114758349, "1.4", chrom="10"), encoding="utf-8")
        with self.assertRaises(vg.InputError):
            gwas.load_signals(p, {"MONDO_0005148": {}}, "")

    def test_curated_lists_skip_mind_and_dementia(self):
        text = (gwas.REFERENCES / "traits.tsv").read_text(encoding="utf-8").split("trait_id", 1)[1].lower()
        for word in ("альцгеймер", "интеллект", "шизофрен", "депресс", "аутизм", "биполяр"):
            self.assertNotIn(word, text)


# ---------- панель: 60 человек, 40 вариантов ----------

PEOPLE = 60
SCORING = "#pgs_id=PGS000001\n#HmPOS_build=GRCh38\nrsID\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos\n"


def make_panel(d: Path):
    rng = random.Random(3)
    names = [f"S{i}" for i in range(PEOPLE)] + ["CHILD", "FAR"]
    lines = ["##fileformat=VCFv4.2\n", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n"]
    scoring, weights = [], []
    for i in range(40):
        pos, (ref, alt) = 10_000 + i * 7_000, rng.choice([("A", "G"), ("C", "T"), ("G", "T"), ("C", "CAT")])
        gts = [f"{rng.random() < .4:d}|{rng.random() < .4:d}" for _ in names]
        lines.append(f"chr20\t{pos}\tv{i}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gts) + "\n")
        w = round(rng.uniform(-1, 1), 3)
        # Половина весов дана для REF, каждый пятый вариант записан по обратной цепи.
        effect, other = (ref, alt) if i % 2 else (alt, ref)
        if i % 5 == 0:
            effect, other = vg.revcomp(effect), vg.revcomp(other)
        scoring.append(f"v{i}\t{effect}\t{other}\t{w}\t20\t{pos}\n")
        weights.append((pos, ref, alt, -w if i % 2 else w, gts))
    synth.write_bgzf(d / "chr20.vcf.gz", "".join(lines))
    with gzip.open(d / "PGS000001.txt.gz", "wt") as fh:
        fh.write(SCORING + "".join(scoring))
    ped = "FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
    ped += "".join(f"F S{i} 0 0 1 GBR EUR\n" for i in range(PEOPLE)) + "F CHILD S1 S2 1 GBR EUR\nF FAR 0 0 1 YRI AFR\n"
    (d / "ped.txt").write_text(ped)
    (d / "scores.tsv").write_text("pgs_id\ttrait_id\tname\tsex\tcitation\tdoi\nPGS000001\tT\tsynthetic\t\tnobody\tnone\n")
    return lines, weights


class RangeServer(BaseHTTPRequestHandler):
    root = Path()

    def do_GET(self):
        data = (self.root / self.path.lstrip("/")).read_bytes()
        m = re.fullmatch(r"bytes=(\d+)-(\d+)", self.headers.get("Range", ""))
        if m:
            data = data[int(m[1]):int(m[2]) + 1]
        self.send_response(206 if m else 200)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def log_message(self, *args):
        pass


class Scores(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.d = Path(cls.tmp.name)
        cls.lines, cls.weights = make_panel(cls.d)
        RangeServer.root = cls.d
        cls.server = HTTPServer(("127.0.0.1", 0), RangeServer)
        threading.Thread(target=cls.server.serve_forever, daemon=True).start()
        cls.url = f"http://127.0.0.1:{cls.server.server_port}/"

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.tmp.cleanup()

    def test_tabix_local_and_remote(self):
        records = [x.rstrip("\n").split("\t") for x in self.lines if x[0] != "#"]
        for src in (self.d / "chr20.vcf.gz", self.url + "chr20.vcf.gz"):
            t = tabix.Tabix(src)
            for beg, end in ((1, 9_999), (10_000, 10_000), (24_000, 80_000), (1, 400_000), (283_000, 283_000)):
                want = [r for r in records if beg <= int(r[1]) <= end]
                self.assertEqual(list(t.query("20", beg, end)), want)
            self.assertEqual(list(t.query("7", 1, 100)), [])

    def build(self, base):
        out = self.d / f"ref{len(base)}"
        a = type("A", (), dict(reference=out, samples=base + "ped.txt", scores=self.d / "scores.tsv", only=[],
                               scoring=base + "{id}.txt.gz", panel=base + "chr{chrom}.vcf.gz"))
        with redirect_stdout(io.StringIO()):
            self.assertEqual(pgs.cmd_build(a), 0)
        return pgs.read_reference(out / "PGS000001.tsv.gz")

    def test_build(self):
        for base in (str(self.d) + "/", self.url):
            meta, rows = self.build(base)
            self.assertEqual((meta["used"], meta["samples"]), (40, PEOPLE))    # без ребёнка и не европейца
            for r, (pos, ref, alt, w, gts) in zip(rows, self.weights):
                self.assertEqual((r["pos"], r["ref"], r["alt"]), (pos, ref, alt))
                self.assertAlmostEqual(r["weight"], w)
                self.assertEqual(r["panel"], [g.count("1") for g in gts[:PEOPLE]])

    def test_place_is_exact_when_everything_is_read(self):
        _, rows = self.build(str(self.d) + "/")
        r = pgs.evaluate(rows, [(float(v["panel"][5]), 0.0) for v in rows])
        self.assertEqual(r["reliability"], 1.0)
        self.assertEqual(r["interval"][0], r["interval"][1])

    def test_few_variants_are_not_reported(self):
        _, rows = self.build(str(self.d) + "/")
        r = pgs.evaluate(rows, [(1.0, 0.0) if i < 8 else None for i in range(40)])
        self.assertLess(r["reliability"], pgs.MIN_RELIABILITY)
        self.assertLess(r["interval"][0] + 30, r["interval"][1])

    def test_uncertain_imputation_widens_the_range(self):
        _, rows = self.build(str(self.d) + "/")
        sure = pgs.evaluate(rows, [(1.0, 0.0)] * 40)
        vague = pgs.evaluate(rows, [(1.0, 0.5)] * 40)
        self.assertLess(vague["reliability"], sure["reliability"])
        self.assertLess(vague["interval"][0], sure["interval"][0])

    def test_score_command_on_chip_with_placeholder_alt(self):
        self.build(str(self.d) + "/")
        rows = []
        for pos, ref, alt, _, gts in self.weights:
            a = [alt if x == "1" else ref for x in gts[5].split("|")]
            shown = alt if alt in a or len(alt) > 1 else "A" if ref != "A" else "C"    # ALT в 0/0 условный
            rows.append((f"v{pos}", "20", pos, ref, shown, *a, "ok"))
        synth.genotype_table(self.d / "g.tsv.gz", rows)
        a = type("A", (), dict(scores=self.d / "scores.tsv", reference=self.d / f"ref{len(str(self.d)) + 1}",
                               genotypes=self.d / "g.tsv.gz", imputed=None, out_dir=self.d / "out"))
        with redirect_stdout(io.StringIO()):
            pgs.cmd_score(a)
        s = json.loads((self.d / "out/pgs.json").read_text(encoding="utf-8"))["scores"][0]
        self.assertEqual((s["read"], s["shown"]), (40, True))
        self.assertIn("не вероятность", (self.d / "out/pgs.md").read_text(encoding="utf-8"))


class Imputation(unittest.TestCase):
    def geno(self, a1, a2, ref="G", alt="T"):
        return vg.Geno("x", "20", 5, ref, alt, a1, a2, "ok", False, "20", 5)

    def test_placeholder_alt_is_replaced_by_the_known_one(self):
        sites = [("G", "C", 0.001), ("G", "A", 0.3)]
        self.assertEqual(impute.choose(self.geno("G", "G"), sites), ("G", "A", "0/0"))
        self.assertEqual(impute.choose(self.geno("G", "C", alt="C"), sites), ("G", "C", "0/1"))
        self.assertIsNone(impute.choose(self.geno("G", "T"), sites))
        self.assertIsNone(impute.choose(self.geno("A", "A", ref="A"), sites))
        self.assertEqual(impute.choose(self.geno("A", "A", ref="", alt=""), sites), ("G", "A", "1/1"))

    def test_prepare_and_command(self):
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            synth.genotype_table(t / "g.tsv.gz", [(f"m{c}", str(c), 100, "G", "T", "G", "G", "ok") for c in range(1, 23)]
                                 + [("lost", "1", 200, "C", "T", "C", "T", "ok"), ("nc", "1", 300, "C", "T", "", "", "nocall")])
            (t / "sites.vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(
                f"chr{c}\t100\t.\tG\tA,C\t.\t.\tAF=0.4,0.01\n" for c in range(1, 23)))
            a = type("A", (), dict(sites=t / "sites.vcf", genotypes=t / "g.tsv.gz", work_dir=t, no_chr=False, min_markers=1))
            with redirect_stdout(io.StringIO()) as said:
                impute.cmd_prepare(a)
            self.assertIn("22, отброшено 1", said.getvalue())
            last = gzip.open(t / "target.chr22.vcf.gz", "rt").read().splitlines()[-1]
            self.assertEqual(last.split("\t"), ["chr22", "100", "m22", "G", "A", ".", "PASS", ".", "GT", "0/0"])
            cmd = impute.command(type("A", (), dict(cache=t, work_dir=t, memory=8, threads=2)), "22")
            self.assertIn("ap=true", cmd)

    def test_maps_get_the_panel_chromosome_names(self):
        with tempfile.TemporaryDirectory() as t:
            t = Path(t)
            with zipfile.ZipFile(t / "m.zip", "w") as z:
                for c in impute.CHROMS:
                    z.writestr(f"plink.chr{c}.GRCh38.map", f"{c}\t.\t0.1\t1000\n")
            self.assertEqual(impute.unpack_maps(t / "m.zip", t), 22)
            self.assertEqual((t / "chr7.map").read_text(), "chr7\t.\t0.1\t1000\n")

    def test_reading_beagle_output(self):
        head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / "chr20.vcf"
            path.write_text(head + "chr20\t5\t.\tG\tA\t.\tPASS\tDR2=0.9;AF=0.4;IMP\tGT:DS:AP1:AP2\t0|1:1.1:0.2:0.9\n"
                            "chr20\t9\t.\tC\tT\t.\tPASS\tDR2=1.00;AF=0.5\tGT\t1|1\n")
            got = pgs.read_imputed(t + "/chr{chrom}.vcf", {"20": {5, 9}})
            self.assertAlmostEqual(got["20", 5, "G", "A"][0], 1.1)
            self.assertAlmostEqual(got["20", 5, "G", "A"][1], 0.16 + 0.09)
            self.assertEqual(got["20", 9, "C", "T"], (2.0, 0.0))
            path.write_text(head + "chr20\t5\t.\tG\tA\t.\tPASS\tDR2=0.9;IMP\tGT:DS\t0|1:1.1\n")
            with self.assertRaises(vg.InputError):
                pgs.read_imputed(t + "/chr{chrom}.vcf", {"20": {5}})


if __name__ == "__main__":
    unittest.main()
