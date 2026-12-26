"""Чтение файлов, сборка, перевод координат, мтДНК, сравнение аллелей."""

import tempfile
import unittest
from collections import Counter
from pathlib import Path

import synth
import vgkit as vg


def write(text, suffix=".txt"):
    f = tempfile.NamedTemporaryFile("w", suffix=suffix, delete=False, encoding="utf-8")
    f.write(text)
    f.close()
    return Path(f.name)


def geno(ref="G", alt="A", a1="G", a2="G", state="ok", pos=100):
    return vg.Geno("x", "1", pos, ref, alt, a1, a2, state, False, "1", pos)


class Readers(unittest.TestCase):
    def test_23andme_table(self):
        p = write("# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAG\nrs2\tMT\t200\tC\n"
                  "rs3\tX\t300\t--\ni4\t2\t400\tDI\n")
        got = list(vg.read_genotypes(p))
        self.assertEqual([g.state for g in got], ["ok", "ok", "nocall", "indel_code"])
        self.assertEqual(got[0].alleles, ["A", "G"])
        self.assertEqual(got[1].alleles, ["C"])

    def test_ancestry_table_uses_numeric_chromosomes(self):
        p = write("#AncestryDNA\nrsid\tchromosome\tposition\tallele1\tallele2\n"
                  "rs1\t23\t100\tA\tA\nrs2\t26\t200\tG\tG\nrs3\t1\t300\t0\t0\n")
        got = list(vg.read_genotypes(p))
        self.assertEqual([g.chrom for g in got], ["X", "MT", "1"])
        self.assertEqual(got[2].state, "nocall")

    def test_quoted_csv(self):
        p = write('RSID,CHROMOSOME,POSITION,RESULT\n"rs1","1","100","AC"\n')
        self.assertEqual(next(vg.read_genotypes(p)).alleles, ["A", "C"])

    def test_vcf_multiallelic_filter_and_symbolic(self):
        p = write(synth.HEAD + synth.row(1, 100, "a", "G", "A,T", "1|2")
                  + synth.row(1, 200, "b", "G", "A", "0/1", "LowQual")
                  + synth.row(1, 300, "c", "G", "<DEL>", "0/1") + synth.row(1, 400, "d", "G", "A", "./1"), ".vcf")
        a, b, c, d = vg.read_genotypes(p)
        self.assertEqual((a.alleles, a.phased), (["A", "T"], True))
        self.assertEqual([b.state, c.state, d.state], ["filtered", "symbolic", "nocall"])

    def test_vcf_without_samples_is_rejected(self):
        p = write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", ".vcf")
        with self.assertRaises(vg.InputError):
            list(vg.read_genotypes(p))


class Build(unittest.TestCase):
    def test_coordinates_beat_missing_header(self):
        self.assertEqual(vg.decide_build([], Counter(GRCh37=19, other=1))[0], "GRCh37")

    def test_conflict_is_an_error(self):
        with self.assertRaises(vg.InputError):
            vg.decide_build(["##reference=GRCh38"], Counter(GRCh37=20))

    def test_old_build_is_an_error(self):
        with self.assertRaises(vg.InputError):
            vg.decide_build([], Counter(other=20))

    def test_no_evidence_is_an_error(self):
        with self.assertRaises(vg.InputError):
            vg.decide_build([], Counter())


class Lift(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.chain = vg.Chain(write(synth.chain_text(), ".chain"))

    def test_markers(self):
        for chrom, p37, p38 in vg.BUILD_MARKERS.values():
            self.assertEqual(self.chain.lift(chrom, p37), (chrom, p38, "+"))

    def test_reverse_strand_flips_alleles(self):
        g = vg.Geno("x", "21", synth.BLOCK + 100, "G", "A", "G", "A", "ok")
        r = vg.lift_geno(g, self.chain)
        self.assertEqual((r.strand, r.ref, r.alt, r.a1, r.a2), ("-", "C", "T", "C", "T"))

    def test_gap_leaves_marker_unmapped(self):
        self.assertEqual(vg.lift_geno(vg.Geno("x", "20", 5_000_000, "T", "C", "T", "C", "ok"), self.chain).pos38, 0)

    def test_indel_across_gap_is_not_lifted(self):
        g = vg.Geno("x", "20", synth.BLOCK + 100_000, "CTT", "C", "CTT", "C", "ok")
        self.assertEqual(vg.lift_geno(g, self.chain).pos38, 0)


class Mitochondria(unittest.TestCase):
    rcrs = vg.load_rcrs()

    def markers(self, yoruba):
        return [(p, self.rcrs[(vg.yoruba_to_rcrs(p) if yoruba else p) - 1]) for p in range(4000, 12000, 200)]

    def test_detects_both_systems(self):
        self.assertEqual(vg.detect_mt_reference(self.markers(True), self.rcrs)[0], "NC_001807")
        self.assertEqual(vg.detect_mt_reference(self.markers(False), self.rcrs)[0], "rCRS")

    def test_few_markers_mean_unknown(self):
        self.assertEqual(vg.detect_mt_reference(self.markers(True)[:5], self.rcrs)[0], "unknown")

    def test_known_shifts(self):
        self.assertEqual([vg.yoruba_to_rcrs(p) for p in (73, 12706, 16322)], [73, 12705, 16320])
        self.assertIsNone(vg.yoruba_to_rcrs(310))


class Compare(unittest.TestCase):
    def check(self, g, ref, alt, status, copies=0, pos=100):
        self.assertEqual(vg.compare(g, pos, ref, alt), (status, copies))

    def test_snv(self):
        self.check(geno(a2="A"), "G", "A", "variant", 1)
        self.check(geno(a1="A", a2="A"), "G", "A", "variant", 2)
        self.check(geno(), "G", "A", "reference")
        self.check(geno(), "G", "T", "reference_alt_differs")
        self.check(geno(a2="A"), "G", "T", "other_allele")
        self.check(geno(a1="", a2="", state="nocall"), "G", "A", "nocall")

    def test_indel_is_matched_by_sequence(self):
        self.check(geno("CTT", "C", "CTT", "C"), "CTT", "C", "variant", 1)
        self.check(geno("CTTT", "CT", "CTTT", "CT"), "CTT", "C", "variant", 1)
        self.check(geno("C", "T", "C", "C"), "CTT", "C", "not_tested")
        self.check(geno("", "", "C", "C"), "CTT", "C", "not_tested")

    def test_snv_record_does_not_answer_for_indel_record(self):
        self.check(geno("CTT", "C", "CTT", "CTT"), "C", "T", "not_tested")


if __name__ == "__main__":
    unittest.main()
