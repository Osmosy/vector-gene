"""Синтетические данные для тестов. Гены, варианты и человек вымышлены.

Настоящие здесь только координаты контрольных маркеров сборки и позиции мтДНК: без них
не проверить определение сборки и системы координат.
"""

import datetime
import gzip
import struct
import sys
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VECTOR = ROOT / "skills/vector"
for sub in ("_lib", "interpretation_rules/scripts", "local_screening/scripts",
            "genotype_intake/scripts", "pharmacogenomics/scripts", "coverage_report/scripts",
            "common_disease_risk/scripts", "genome_report/scripts", "lab_report_check/scripts"):
    sys.path.insert(0, str(VECTOR / sub))
import tabix  # noqa: E402
import vgkit as vg  # noqa: E402

SHIFT = 5000            # синтетический участок chr20 сдвинут в GRCh38 на 5000
BLOCK = 1_000_000


def chain_text() -> str:
    """Chain-файл: окрестности контрольных маркеров, прямой участок chr20 и обратный chr21."""
    out, n = [], 1

    def add(chrom, s37, s38, size, strand="+"):
        nonlocal n
        q = 200_000_000
        start = s38 if strand == "+" else q - s38 - size
        out.append(f"chain 1 chr{chrom} 300000000 + {s37} {s37 + size} chr{chrom} {q} {strand} "
                   f"{start} {start + size} {n}\n{size}\n")
        n += 1

    for chrom, p37, p38 in vg.BUILD_MARKERS.values():
        add(chrom, p37 - 1, p38 - 1, 1)
    add("20", BLOCK, BLOCK + SHIFT, 100_000)
    add("21", BLOCK, BLOCK + SHIFT, 100_000, "-")
    return "\n".join(out)


def row(chrom, pos, ident, ref, alt, gt, flt="."):
    return f"chr{chrom}\t{pos}\t{ident}\t{ref}\t{alt}\t.\t{flt}\t.\tGT\t{gt}\n"


HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n"


def mt_rows(yoruba: bool) -> str:
    """Эталонные мт-маркеры и позиция 12706: у NC_001807 это rCRS 12705, а не мутация."""
    rcrs = vg.load_rcrs()
    out = []
    for pos in range(4000, 12000, 200):
        base = rcrs[(vg.yoruba_to_rcrs(pos) if yoruba else pos) - 1]
        out.append(row("M", pos, f"mt{pos}", base, "A" if base != "A" else "G", "0/0"))
    out.append(row("M", 12706, "mt12706", "T", "C", "1/1"))
    return "".join(out)


def chip_vcf(yoruba_mt: bool = True) -> str:
    rows = [HEAD]
    for rs, (chrom, p37, _) in vg.BUILD_MARKERS.items():
        rows.append(row(chrom, p37, rs, "A", "G", "0/0"))
    b = BLOCK
    rows += [
        row(20, b + 100, "s_carrier", "G", "A", "0/1"),
        row(20, b + 200, "s_dominant", "C", "T", "0/1"),
        row(20, b + 300, "s_conflict", "A", "G", "0/1"),
        row(20, b + 400, "s_homrec", "C", "T", "1/1"),
        row(20, b + 500, "s_nocall", "G", "A", "./."),
        row(20, b + 600, "s_altdiffers", "C", "A", "0/0"),     # в базе здесь C>T
        row(20, b + 700, "s_del", "CTT", "C", "0/1"),
        row(20, b + 800, "s_snv_at_indel", "A", "G", "0/1"),   # в базе здесь делеция
        row(20, b + 900, "s_pair1", "G", "T", "0/1"),
        row(20, b + 950, "s_pair2", "G", "C", "0/1"),
        row(20, b + 1000, "s_common", "T", "C", "0/1"),
        row(20, b + 1100, "s_filtered", "T", "C", "0/1", "LowQual"),
        row(20, 5_000_000, "s_unmapped", "T", "C", "0/1"),
        row(21, b + 100, "s_reverse", "G", "A", "0/1"),
    ]
    return "".join(rows) + mt_rows(yoruba_mt)


P2 = "criteria_provided,_multiple_submitters,_no_conflicts"


def clinvar_vcf() -> str:
    s = BLOCK + SHIFT
    rev = BLOCK + SHIFT + 100_000 - 100 + 1    # обратная цепь: позиция b+100 участка chr21

    def rec(chrom, pos, ident, ref, alt, sig, gene, rev_stat=P2, extra=""):
        return (f"{chrom}\t{pos}\t{ident}\t{ref}\t{alt}\t.\t.\tCLNSIG={sig};CLNREVSTAT={rev_stat};"
                f"GENEINFO={gene}:1;CLNDN=Synthetic_disease;CLNDISDB=MONDO:MONDO:0000001{extra}\n")

    return "".join([
        f"##fileformat=VCFv4.1\n##fileDate={datetime.date.today().isoformat()}\n##reference=GRCh38\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        rec(20, s + 100, "1", "G", "A", "Pathogenic", "SYNAR", extra=";AF_EXAC=0.0005"),
        rec(20, s + 200, "2", "C", "T", "Likely_pathogenic", "SYNAD"),
        rec(20, s + 300, "3", "A", "G", "Conflicting_classifications_of_pathogenicity", "SYNAD",
            "criteria_provided,_conflicting_classifications",
            ";CLNSIGCONF=Pathogenic_(2)|Uncertain_significance_(3)"),
        rec(20, s + 400, "4", "C", "T", "Pathogenic/Likely_pathogenic", "SYNAR2"),
        rec(20, s + 500, "5", "G", "A", "Pathogenic", "SYNAR"),
        rec(20, s + 600, "6", "C", "T", "Pathogenic", "SYNAR"),
        rec(20, s + 700, "7", "CTT", "C", "Pathogenic", "SYNAD"),
        rec(20, s + 800, "8", "AG", "A", "Pathogenic", "SYNAR"),
        rec(20, s + 900, "9", "G", "T", "Pathogenic", "SYNPAIR"),
        rec(20, s + 950, "10", "G", "C", "Pathogenic", "SYNPAIR"),
        rec(20, s + 1000, "11", "T", "C", "risk_factor", "SYNRISK",
            "no_assertion_criteria_provided", ";AF_TGP=0.4"),
        rec(20, s + 1100, "12", "T", "C", "Pathogenic", "SYNAR"),
        rec(20, s + 1200, "13", "T", "C", "Uncertain_significance", "SYNAR"),
        rec(20, s + 1300, "14", "T", "C", "Pathogenic", "SYNAR"),
        rec(21, rev, "15", "C", "T", "Pathogenic", "SYNREV"),
        rec("MT", 12706, "16", "T", "C", "Likely_pathogenic", "SYNMT", "reviewed_by_expert_panel"),
    ])


def gencc_tsv() -> str:
    rows = [("SYNAR", "Autosomal recessive"), ("SYNAR2", "Autosomal recessive"),
            ("SYNPAIR", "Autosomal recessive"), ("SYNREV", "Autosomal recessive"),
            ("SYNAD", "Autosomal dominant")]
    return "gene_symbol\tdisease_curie\tclassification_title\tmoi_title\n" + "".join(
        f"{g}\tMONDO:0000001\tDefinitive\t{m}\n" for g, m in rows)


# ---------- BGZF и индекс .tbi: чтобы проверить чтение по частям без htslib ----------

def _block(data: bytes) -> bytes:
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = c.compress(data) + c.flush()
    return (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(body) + 25) + body
            + struct.pack("<II", zlib.crc32(data), len(data)))


def write_bgzf(path, text: str, size: int = 400) -> None:
    """VCF в BGZF с маленькими блоками и индексом рядом: строки часто рвутся на границе блоков."""
    raw = text.encode()
    chunks = [raw[i:i + size] for i in range(0, len(raw), size)]
    starts, packed = [], b""
    for c in chunks:
        starts.append(len(packed))
        packed += _block(c)
    Path(path).write_bytes(packed + _block(b""))

    def virtual(offset: int) -> int:
        return starts[offset // size] << 16 | offset % size if offset < len(raw) else len(packed) << 16

    refs, at = {}, 0
    for line in raw.splitlines(keepends=True):
        if not line.startswith(b"#"):
            f = line.split(b"\t", 5)
            beg = int(f[1]) - 1
            end = beg + len(f[3])
            number = next(first + (beg >> shift) for shift, first in reversed(tabix.LEVELS)
                          if beg >> shift == (end - 1) >> shift)
            bins, linear = refs.setdefault(f[0], ({}, {}))
            bins.setdefault(number, []).append((virtual(at), virtual(at + len(line))))
            linear.setdefault(beg >> 14, virtual(at))
        at += len(line)
    names = b"".join(n + b"\0" for n in refs)
    out = b"TBI\x01" + struct.pack("<8i", len(refs), 2, 1, 2, 0, 35, 0, len(names)) + names
    for bins, linear in refs.values():
        out += struct.pack("<i", len(bins))
        for number, chunk in bins.items():
            out += struct.pack("<Ii", number, len(chunk)) + b"".join(struct.pack("<QQ", *c) for c in chunk)
        last, table = 0, []
        for i in range(max(linear) + 1):
            last = linear.get(i, last)
            table.append(last)
        out += struct.pack(f"<i{len(table)}Q", len(table), *table)
    Path(str(path) + ".tbi").write_bytes(gzip.compress(out))


# ---------- частые болезни ----------

GWAS_HEAD = ("PUBMEDID\tINITIAL SAMPLE SIZE\tCHR_ID\tCHR_POS\tMAPPED_GENE\tSTRONGEST SNP-RISK ALLELE\t"
             "RISK ALLELE FREQUENCY\tP-VALUE\tOR or BETA\t95% CI (TEXT)\tMAPPED_TRAIT_URI\n")


def gwas_row(rsid, allele, pos, value, p="1E-20", raf="0.3", ci="[1.1-1.3]", chrom="20", trait="MONDO_0005148",
             sample="5,000 European ancestry cases, 9,000 European ancestry controls"):
    return (f"1\t{sample}\t{chrom}\t{pos}\tSYNGENE\t{rsid}-{allele}\t{raf}\t{p}\t{value}\t{ci}\t"
            f"http://purl.obolibrary.org/obo/{trait}\n")


def genotype_table(path, rows, platform="chip", sex="undetermined") -> None:
    """genotypes.tsv.gz напрямую: (id, хромосома, позиция GRCh38, ref, alt, a1, a2, состояние)."""
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        vg.write_header(fh, {"source": "synthetic.vcf", "build": "GRCh38", "platform": platform, "sex": sex})
        for ident, chrom, pos, ref, alt, a1, a2, state in rows:
            vg.write_row(fh, vg.Geno(ident, chrom, pos, ref, alt, a1, a2, state, False, chrom, pos))
