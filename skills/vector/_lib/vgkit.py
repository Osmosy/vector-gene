"""Общие функции навыков skills/vector: чтение генотипов, сборка, перевод координат.

Только стандартная библиотека. Файл пациента читается с диска, наружу ничего не уходит.
"""

from __future__ import annotations

import csv
import gzip
import io
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterator, NamedTuple

COMP = str.maketrans("ACGTN", "TGCAN")
AUTOSOMES = {str(i) for i in range(1, 23)}
CHROMS = AUTOSOMES | {"X", "Y", "MT"}
NUMERIC_CHROMS = {"23": "X", "24": "Y", "25": "X", "26": "MT"}  # запись AncestryDNA и PLINK

GRCH37_CHR1 = 249250621
GRCH38_CHR1 = 248956422

# rsID: (хромосома, позиция GRCh37, позиция GRCh38). Частые маркеры, есть почти на любом чипе.
BUILD_MARKERS = {
    "rs1801133": ("1", 11856378, 11796321),
    "rs6025": ("1", 169519049, 169549811),
    "rs4988235": ("2", 136608646, 135851076),
    "rs16891982": ("5", 33951693, 33951588),
    "rs1800562": ("6", 26093141, 26092913),
    "rs1799945": ("6", 26091179, 26090951),
    "rs7903146": ("10", 114758349, 112998590),
    "rs4244285": ("10", 96541616, 94781859),
    "rs1799963": ("11", 46761055, 46739505),
    "rs1815739": ("11", 66328095, 66560624),
    "rs4149056": ("12", 21331549, 21178615),
    "rs671": ("12", 112241766, 111803962),
    "rs12913832": ("15", 28365618, 28120472),
    "rs1426654": ("15", 48426484, 48134287),
    "rs762551": ("15", 75041917, 74749576),
    "rs9923231": ("16", 31107689, 31096368),
    "rs17822931": ("16", 48258198, 48224287),
    "rs9939609": ("16", 53820527, 53786615),
    "rs12979860": ("19", 39738787, 39248147),
    "rs7412": ("19", 45412079, 44908822),
}


class InputError(ValueError):
    """Файл не читается или не хватает данных, чтобы продолжать без догадок."""


class Geno(NamedTuple):
    """Один маркер. После перевода аллели записаны по прямой цепи GRCh38."""

    id: str
    chrom: str
    pos: int
    ref: str          # пусто для таблиц без эталонного аллеля (23andMe и похожие)
    alt: str          # через запятую; пусто, если неизвестен
    a1: str
    a2: str           # пусто у гаплоидного генотипа
    state: str        # ok | nocall | filtered | indel_code | symbolic
    phased: bool = False
    chrom38: str = ""
    pos38: int = 0    # 0 — перевести не удалось
    strand: str = "+"

    @property
    def alleles(self) -> list[str]:
        return [a for a in (self.a1, self.a2) if a]


COLUMNS = list(Geno._fields)


def open_text(path: str | Path) -> io.TextIOBase:
    path = Path(path)
    if not path.is_file():
        raise InputError(f"нет файла {path}")
    with path.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return path.open("r", encoding="utf-8", errors="replace", newline="")


def norm_chrom(raw: str) -> str:
    c = raw.strip().strip('"')
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    if c in ("M", "MITO"):
        return "MT"
    if c in ("XY", "PAR"):
        return "X"
    return NUMERIC_CHROMS.get(c, c)


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def trim(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Короткая запись варианта: без общего хвоста и общего начала."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


# ---------- чтение файлов ----------

def sniff(path: str | Path) -> str:
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##fileformat=VCF") or line.startswith("#CHROM"):
                return "vcf"
            if line.startswith("#") or not line.strip():
                continue
            return "table"
    raise InputError(f"{path}: пустой файл")


def _read_vcf(path, sample: str | None, meta: dict) -> Iterator[Geno]:
    column = None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                meta.setdefault("header", []).append(line.rstrip("\r\n"))
                continue
            f = line.rstrip("\r\n").split("\t")
            if line.startswith("#CHROM"):
                samples = f[9:]
                if not samples:
                    raise InputError("в VCF нет колонки с образцом: генотипов в файле нет")
                if sample is None and len(samples) > 1:
                    raise InputError(f"в VCF несколько образцов, укажите --sample: {', '.join(samples[:10])}")
                if sample is not None and sample not in samples:
                    raise InputError(f"образца {sample} нет, есть: {', '.join(samples[:10])}")
                column = 9 + (samples.index(sample) if sample else 0)
                continue
            if column is None:
                raise InputError("в VCF нет строки #CHROM")
            if len(f) <= column:
                continue
            chrom = norm_chrom(f[0])
            if chrom not in CHROMS:
                meta["other_contigs"] = meta.get("other_contigs", 0) + 1
                continue
            keys = f[8].split(":")
            if "GT" not in keys:
                continue
            gt = f[column].split(":")[keys.index("GT")]
            ref = f[3].upper()
            alts = [a for a in f[4].upper().split(",") if a != "."]
            pool = [ref, *alts]
            idx = re.split(r"[/|]", gt)
            shown = ",".join(a for a in alts if re.fullmatch(r"[ACGTN]+", a))
            base = dict(id=f[2], chrom=chrom, pos=int(f[1]), ref=ref, alt=shown, phased="|" in gt)
            if any(not i.isdigit() for i in idx) or len(idx) > 2:
                yield Geno(a1="", a2="", state="nocall", **base)
                continue
            called = [pool[int(i)] if int(i) < len(pool) else "" for i in idx]
            if any(not re.fullmatch(r"[ACGTN]+", a) for a in called):
                yield Geno(a1="", a2="", state="symbolic", **base)
                continue
            state = "ok" if f[6] in (".", "PASS", "") else "filtered"
            yield Geno(a1=called[0], a2=called[1] if len(called) == 2 else "", state=state, **base)


def _read_table(path, meta: dict) -> Iterator[Geno]:
    """23andMe, Genotek, MyHeritage, FTDNA (4 колонки) и AncestryDNA (5 колонок)."""
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                meta.setdefault("header", []).append(line.rstrip("\r\n"))
                continue
            if not line.strip():
                continue
            line = line.rstrip("\r\n")
            sep = "\t" if "\t" in line else ("," if "," in line else None)
            f = [x.strip().strip('"') for x in (line.split(sep) if sep else line.split())]
            if len(f) < 4 or not f[2].isdigit():
                if f and f[0].lower() in ("rsid", "snp", "name"):
                    continue
                meta["bad_lines"] = meta.get("bad_lines", 0) + 1
                continue
            chrom = norm_chrom(f[1])
            if chrom not in CHROMS:
                meta["other_contigs"] = meta.get("other_contigs", 0) + 1
                continue
            geno = "".join(f[3:5]).upper().replace(" ", "").replace("/", "")
            base = dict(id=f[0], chrom=chrom, pos=int(f[2]), ref="", alt="")
            if re.fullmatch(r"[ACGT]{1,2}", geno):
                yield Geno(a1=geno[0], a2=geno[1:], state="ok", **base)
            elif re.fullmatch(r"[ID]{1,2}", geno):
                yield Geno(a1="", a2="", state="indel_code", **base)
            else:
                yield Geno(a1="", a2="", state="nocall", **base)


def read_genotypes(path, sample: str | None = None, meta: dict | None = None) -> Iterator[Geno]:
    meta = {} if meta is None else meta
    meta["format"] = sniff(path)
    return _read_vcf(path, sample, meta) if meta["format"] == "vcf" else _read_table(path, meta)


# ---------- сборка генома ----------

def build_from_header(header: list[str]) -> str | None:
    text = "\n".join(header)
    m = re.search(r"##contig=<ID=(?:chr)?1,[^>]*length=(\d+)", text)
    if m:
        return {GRCH37_CHR1: "GRCh37", GRCH38_CHR1: "GRCh38"}.get(int(m.group(1)))
    votes = set()
    if re.search(r"(?i)grch37|hg19|b37\b|human_g1k_v37|build 37", text):
        votes.add("GRCh37")
    if re.search(r"(?i)grch38|hg38|b38\b|build 38", text):
        votes.add("GRCh38")
    return votes.pop() if len(votes) == 1 else None


def build_vote(ident: str, chrom: str, pos: int) -> str | None:
    hit = BUILD_MARKERS.get(ident)
    if not hit or hit[0] != chrom:
        return None
    return {hit[1]: "GRCh37", hit[2]: "GRCh38"}.get(pos, "other")


def decide_build(header: list[str], votes: Counter) -> tuple[str, str]:
    """Сборка и основание. Расхождение или отсутствие признаков — ошибка, а не догадка."""
    declared = build_from_header(header)
    known = sum(votes.values())
    top, n = votes.most_common(1)[0] if votes else (None, 0)
    if known >= 3 and n / known >= 0.9 and top != "other":
        if declared and declared != top:
            raise InputError(f"заголовок говорит {declared}, а координаты маркеров — {top}; укажите --build")
        return top, f"по координатам {n} из {known} контрольных маркеров"
    if known >= 3:
        raise InputError(f"координаты контрольных маркеров не совпали с одной сборкой ({dict(votes)}); "
                         "возможно, это GRCh36 — такой файл сначала нужно перевести")
    if declared:
        return declared, "по заголовку файла"
    raise InputError("сборку определить не удалось; укажите --build GRCh37 или --build GRCh38")


# ---------- перевод координат ----------

class Chain:
    """Перевод координат по chain-файлу UCSC или Ensembl, только основные хромосомы."""

    SHIFT = 17

    def __init__(self, path):
        self.bins: dict[str, dict[int, list[tuple]]] = defaultdict(lambda: defaultdict(list))
        blocks = 0
        cur = None
        with open_text(path) as fh:
            for line in fh:
                f = line.split()
                if not f:
                    cur = None
                elif f[0] == "chain":
                    src, dst = norm_chrom(f[2]), norm_chrom(f[7])
                    if src in CHROMS and dst in CHROMS and f[4] == "+":
                        cur = [src, int(f[5]), dst, int(f[8]), f[9], int(f[10])]
                    else:
                        cur = None
                elif cur:
                    size = int(f[0])
                    src, s, dst, size_dst, strand, t = cur
                    block = (s, s + size, dst, t, strand, size_dst)
                    for b in range(s >> self.SHIFT, ((s + size - 1) >> self.SHIFT) + 1):
                        self.bins[src][b].append(block)
                    blocks += 1
                    if len(f) == 3:
                        cur[1] = s + size + int(f[1])
                        cur[5] = t + size + int(f[2])
        if not blocks:
            raise InputError(f"{path}: не похоже на chain-файл")

    def lift(self, chrom: str, pos: int) -> tuple[str, int, str] | None:
        p = pos - 1
        for s, e, dst, t, strand, size in self.bins.get(chrom, {}).get(p >> self.SHIFT, ()):
            if s <= p < e:
                q = t + (p - s)
                return (dst, q + 1, "+") if strand == "+" else (dst, size - q, "-")
        return None


def lift_geno(g: Geno, chain: Chain | None) -> Geno:
    """chain=None — файл уже в GRCh38. Инделы на обратной цепи не переводятся."""
    if chain is None:
        return g._replace(chrom38=g.chrom, pos38=g.pos)
    hit = chain.lift(g.chrom, g.pos)
    if hit is None:
        return g
    chrom, pos, strand = hit
    if strand == "+":
        # Конец эталонного аллеля должен попасть туда же: иначе индел пересекает разрыв сборки.
        if len(g.ref) > 1:
            end = chain.lift(g.chrom, g.pos + len(g.ref) - 1)
            if end != (chrom, pos + len(g.ref) - 1, "+"):
                return g
        return g._replace(chrom38=chrom, pos38=pos)
    if any(len(a) > 1 for a in [g.ref, *g.alt.split(","), g.a1, g.a2]):
        return g
    alt = ",".join(revcomp(a) for a in g.alt.split(",")) if g.alt else ""
    return g._replace(chrom38=chrom, pos38=pos, strand="-", ref=revcomp(g.ref), alt=alt,
                      a1=revcomp(g.a1), a2=revcomp(g.a2))


# ---------- митохондрия ----------

def load_rcrs() -> str:
    path = Path(__file__).resolve().parents[1] / "genotype_intake" / "references" / "rCRS_NC_012920.1.fasta"
    seq = "".join(x.strip() for x in path.read_text().splitlines() if not x.startswith(">")).upper()
    if len(seq) != 16569:
        raise InputError(f"rCRS: длина {len(seq)} вместо 16569")
    return seq


def yoruba_to_rcrs(pos: int) -> int | None:
    """hg19 chrM (NC_001807, 16571 п.н.) -> rCRS (NC_012920, 16569 п.н.).

    Последовательности расходятся вставками около 309–315 и 16193 и пропуском rCRS 3107.
    Внутри повторов позиция неоднозначна, там честнее не отвечать.
    """
    if 1 <= pos <= 302:
        return pos
    if 318 <= pos <= 3104:
        return pos - 2
    if 3112 <= pos <= 16182:
        return pos - 1
    if 16197 <= pos <= 16571:
        return pos - 2
    return None


def detect_mt_reference(markers: list[tuple[int, str]], rcrs: str, minimum: int = 20) -> tuple[str, dict]:
    """По какой последовательности даны координаты мтДНК: 'rCRS', 'NC_001807' или 'unknown'.

    markers — (позиция, эталонный аллель; если его нет — прочитанный). Большинство
    позиций у любого человека совпадает с rCRS, поэтому верная система координат даёт
    совпадение около 100 %, а сдвинутая — около 30 %.
    """
    used = [(p, a) for p, a in markers if len(a) == 1 and 318 <= p <= 16182 and yoruba_to_rcrs(p)]
    stats = {"markers": len(used)}
    if len(used) < minimum:
        return "unknown", stats
    same = sum(rcrs[p - 1] == a for p, a in used) / len(used)
    shifted = sum(rcrs[yoruba_to_rcrs(p) - 1] == a for p, a in used) / len(used)
    stats.update(match_rCRS=round(same, 3), match_NC_001807=round(shifted, 3))
    if same >= 0.85 and shifted <= 0.6:
        return "rCRS", stats
    if shifted >= 0.85 and same <= 0.6:
        return "NC_001807", stats
    return "unknown", stats


# ---------- нормализованная таблица ----------

def write_header(fh, meta: dict) -> None:
    for key in ("source", "build", "mt_reference", "platform", "sex"):
        fh.write(f"#{key}={meta.get(key, '')}\n")
    fh.write("\t".join(COLUMNS) + "\n")


def write_row(fh, g: Geno) -> None:
    fh.write("\t".join((g.id, g.chrom, str(g.pos), g.ref, g.alt, g.a1, g.a2, g.state,
                        "1" if g.phased else "0", g.chrom38, str(g.pos38), g.strand)) + "\n")


def read_table(path) -> tuple[dict, Iterator[Geno]]:
    fh = open_text(path)
    meta: dict[str, str] = {}
    for line in fh:
        if line.startswith("#"):
            key, _, value = line[1:].rstrip("\n").partition("=")
            meta[key] = value
            continue
        if line.rstrip("\n").split("\t") != COLUMNS:
            raise InputError(f"{path}: это не таблица genotype_intake")
        break

    def rows() -> Iterator[Geno]:
        with fh:
            for r in csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
                yield Geno(r[0], r[1], int(r[2]), r[3], r[4], r[5], r[6], r[7], r[8] == "1",
                           r[9], int(r[10]), r[11])

    return meta, rows()


# ---------- сравнение генотипа с вариантом из базы ----------

def compare(g: Geno, pos: int, ref: str, alt: str) -> tuple[str, int]:
    """Что файл говорит о варианте pos:ref>alt (GRCh38). Возвращает (статус, число копий).

    variant                — вариант есть
    reference              — прочитан эталон
    reference_alt_differs  — прочитан эталон, но в файле указан другой ALT. У чипов ALT
                             в таких строках часто проставлен условно, копий варианта 0
    other_allele           — прочитан третий аллель
    not_tested             — запись в этой позиции про другой тип варианта
    nocall                 — не прочитано
    """
    snv = len(ref) == 1 and len(alt) == 1
    alts = [a for a in g.alt.split(",") if a]
    if g.state == "indel_code":
        return "not_tested", 0
    record_is_snv = (not g.ref) or (len(g.ref) == 1 and all(len(a) == 1 for a in alts))
    if snv:
        if g.state != "ok":
            return ("nocall" if len(g.ref) <= 1 else "not_tested"), 0
        alleles = [trim_to_snv(g, a, pos) for a in g.alleles]
        if None in alleles or not (record_is_snv or alt in alleles):
            return "not_tested", 0
        copies = alleles.count(alt)
        if copies:
            return "variant", copies
        if all(a == ref for a in alleles):
            return ("reference" if not alts or alt in alts else "reference_alt_differs"), 0
        return "other_allele", 0
    if not g.ref:
        return "not_tested", 0
    for a in alts:
        if trim(g.pos38, g.ref, a) == (pos, ref, alt):
            if g.state != "ok":
                return "nocall", 0
            copies = g.alleles.count(a)
            if copies:
                return "variant", copies
            return ("reference" if all(x == g.ref for x in g.alleles) else "other_allele"), 0
    return "not_tested", 0


def trim_to_snv(g: Geno, allele: str, pos: int) -> str | None:
    """Аллель из записи (возможно, многонуклеотидной) как один нуклеотид в позиции pos."""
    if len(allele) == 1 and len(g.ref) <= 1:
        return allele
    if allele == g.ref:
        i = pos - g.pos38
        return g.ref[i] if 0 <= i < len(g.ref) else None
    p, r, a = trim(g.pos38, g.ref, allele)
    if len(r) == 1 and len(a) == 1:
        return a if p == pos else (g.ref[pos - g.pos38] if 0 <= pos - g.pos38 < len(g.ref) else None)
    return None
