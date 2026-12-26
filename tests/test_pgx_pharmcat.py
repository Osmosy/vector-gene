"""Сверка выбора диплотипа с тестами самого PharmCAT.

Ожидаемые ответы берутся из Java-тестов и таблицы NAT2 в локальной копии PharmCAT
(fetch_refs.py pharmcat); в репозиторий они не копируются. Без копии тест пропускается.
"""

import os
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "skills/vector/_lib"), str(ROOT / "skills/vector/pharmacogenomics/scripts")]
import pgx  # noqa: E402
import vgkit as vg  # noqa: E402

PHARMCAT = Path(os.environ.get("VECTOR_GENE_CACHE", Path.home() / ".cache/vector-gene")) / "PharmCAT"
JAVA = PHARMCAT / "src/test/java/org/pharmgkb/pharmcat/haplotype"
RESOURCES = PHARMCAT / "src/test/resources/org/pharmgkb/pharmcat/haplotype"
NAT2 = RESOURCES / "NAT2/tests.tsv"

CALL = re.compile(r'\.(variation|missing)\((".*?")\)', re.S)
# Фаза, исследовательский режим и нестандартные записи навыком не поддерживаются.
UNSUPPORTED = ("phased()", "true,", "PhaseSet", "AsIs", "withDefinition", "extraPosition", "duplicate",
               "allowUnknown", "@", "findCombinations")


def expected_and_mode(method):
    """Ожидаемый список диплотипов и признак «только лучшие» из тела Java-метода."""
    text = method.split("assertDiplotypePairs(")[1]
    text = text[:text.find("testMatchNamedAlleles")] if "testMatchNamedAlleles" in text else text[:text.find(";")]
    named = re.match(r"\s*(\w+)\s*,", text)
    if named:   # список объявлен отдельной переменной
        found = re.search(rf"{named[1]}\s*=(.*?);", method, re.S)
        text = found[1] if found else ""
    flags = re.findall(r"\b(true|false)\b", method.split("testMatchNamedAlleles(")[1].split(";")[0])
    wanted = re.findall(r'"([^"]+)"', text)
    if len(flags) > 1 or not (wanted or "new ArrayList<>()" in text):
        return None
    return set(wanted), flags == ["true"]


def java_cases():
    """Методы Java-тестов с одним входом и одним ожидаемым списком: (файл, ген, вход, ответ, режим)."""
    for path in sorted(JAVA.glob("NamedAlleleMatcher*Test.java")):
        text = re.sub(r"(?m)//.*$", "", path.read_text(encoding="utf-8"))
        for method in text.split("@Test")[1:]:
            if method.count("assertDiplotypePairs(") != 1 or "testMatchNamedAlleles(" not in method:
                continue
            answer = expected_and_mode(method)
            files = re.findall(r'getPathToResource\("(?:org/pharmgkb/pharmcat/haplotype/)([^"]+\.vcf)"', method)
            if answer is None:
                continue
            if method.count("new TestVcfBuilder(") == 1:
                builder = method.split("new TestVcfBuilder(")[1].split(".generate()")[0]
                args = [(kind, re.findall(r'"([^"]*)"', raw)) for kind, raw in CALL.findall(builder)]
                if (not args or any(u in builder for u in UNSUPPORTED) or len({a[0] for _, a in args}) != 1
                        or any(kind == "variation" and len(a) != 4 for kind, a in args)):
                    continue
                source, gene = [(k, a[1:]) for k, a in args], args[0][1][0]
            elif len(files) == 1 and path.name != "NamedAlleleMatcherTest.java":
                source, gene = files[0], files[0].split("/")[0].upper()
                if re.search(r"\t[0-9]\|", (RESOURCES / source).read_text(encoding="utf-8")):
                    continue   # фазированные данные
            else:
                continue
            if gene in pgx.LISTED or gene in pgx.SKIPPED:
                continue
            yield path.name, gene, source, *answer


def nat2_cases():
    ids = ("rs1801279", "rs1801280", "rs1799930", "rs1208", "rs1799931")
    for n, line in enumerate(NAT2.read_text(encoding="utf-8").splitlines()[1:], 2):
        d = line.split("\t")
        edits = [("variation", [rs, *d[2 + k].split("/")]) for k, rs in enumerate(ids)]
        if d[0].strip() and d[0] != "none":
            edits += [("missing", [x.split("(")[0].strip()]) for x in d[0].split("),")]
        output = [] if d[7] == "not called" else [x.strip() for x in d[7].split(" or ")]
        yield n, edits, output, d[8].strip() if len(d) > 8 else ""


def genotypes(variants, edits):
    """Файл пациента для теста: всё, что не указано, прочитано как эталон."""
    changed = {}
    for kind, args in edits:
        for rs in args if kind == "missing" else args[:1]:
            changed[rs] = None if kind == "missing" else args[1:3]
    by_pos = {}
    for v in variants:
        pair = changed.get(v["rsid"], [v["ref"], v["ref"]])
        if pair is None:
            continue
        pair = [v["cpicToVcfAlleleMap"].get(a, a) for a in pair]
        g = vg.Geno(v["rsid"] or ".", "1", v["position"], v["ref"], ",".join(v["alts"]), *pair, "ok")
        chrom = vg.norm_chrom(v["chromosome"])
        by_pos.setdefault((chrom, v["position"]), []).append(g._replace(chrom38=chrom, pos38=v["position"]))
    return by_pos


@unittest.skipUnless(JAVA.is_dir(), "нет локальной копии PharmCAT")
class AgainstPharmCAT(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = pgx.Tables(PHARMCAT)

    def call(self, gene, source):
        if isinstance(source, str):
            by_pos = {}
            for g in vg.read_genotypes(RESOURCES / source):
                by_pos.setdefault((g.chrom, g.pos), []).append(g._replace(chrom38=g.chrom, pos38=g.pos))
        else:
            by_pos = genotypes(self.tables.genes[gene]["variants"], source)
        return pgx.call_gene(gene, self.tables, *pgx.split_state(gene, self.tables, by_pos))

    def test_java_cases(self):
        n = 0
        for name, gene, source, wanted, top_only in java_cases():
            r = self.call(gene, source)
            got = set(r["diplotypes"]) | (set() if top_only else set(r["alternatives"]))
            with self.subTest(file=name, gene=gene, source=source):
                self.assertEqual(got, wanted)
            n += 1
        self.assertGreaterEqual(n, 40, "Java-тесты не распознаны: изменился их формат")

    def test_nat2_table(self):
        for n, edits, wanted, pick in nat2_cases():
            with self.subTest(row=n):
                r = self.call("NAT2", edits)
                # Как в nat2Sheet: сверяется выбранный ответ, а без выбора — весь список.
                hets = sum(kind == "variation" and a[1] != a[2] for kind, a in edits)
                rest = r["alternatives"] if hets > 1 and not r["note"] else []
                self.assertEqual(set(r["diplotypes"] + rest), {pick} if pick else set(wanted))


if __name__ == "__main__":
    unittest.main()
