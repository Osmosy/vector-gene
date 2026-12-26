#!/usr/bin/env python3
"""AlphaGenome Variant Impact (AVI) scores WITHOUT an API key.

Reads the public, permissively licensed precomputed AlphaGenome 1 AVI SNV archive
(88.5 GB Tabix file inside a ZIP on deepmind.google.com) using HTTP Range requests.
Only the needed BGZF blocks are downloaded, so a query takes a few seconds and a
few hundred KB — the 88 GB archive is never downloaded in full.

Source: https://deepmind.google.com/science/alphagenome/downloads
Archive: https://deepmind.google.com/science/alphagenome/_/download/atlas/avi_scores_snvs_tabix.zip
Fields:  #CHROM  POS  REF  ALT  raw_score  PHRED
Scope:   SNVs only (GRCh38, 1-based), AlphaGenome 1 AVI. No top-modality / feature
         importances — those need the API-key Atlas client.

Usage:
  python3 alphagenome_atlas_avi_public.py chr19:11105588:G>A
  python3 alphagenome_atlas_avi_public.py --input_file variants.txt --format json -o out.json
"""
import argparse, gzip, io, json, os, struct, sys, time, urllib.request

ZIP_URL = ("https://deepmind.google.com/science/alphagenome/_/download/atlas/"
           "avi_scores_snvs_tabix.zip")
CACHE_DIR = os.path.join(os.path.expanduser("~"), ".cache", "alphagenome")
META_CACHE = os.path.join(CACHE_DIR, "avi_snvs_zip_meta.json")
TBI_CACHE = os.path.join(CACHE_DIR, "avi_snvs.tsv.gz.tbi")

# ---------- HTTP range helpers ----------
def _http(url, start=None, end=None, timeout=120, retries=3):
    last = None
    for attempt in range(retries):
        try:
            headers = {"User-Agent": "vector-gene-avi-public/1.0"}
            if start is not None:
                headers["Range"] = f"bytes={start}-{end if end is not None else ''}"
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
                return data, dict(r.headers)
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"HTTP failed for {url}: {last}")

def _head_size(url):
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "vector-gene-avi-public/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return int(r.headers.get("Content-Length", "0"))

# ---------- ZIP discovery (ZIP64 aware) ----------
def _parse_extra(extra, fields):
    """fields: list of 32-bit values from the central dir header; returns dict."""
    out = {}
    p = 0
    while p + 4 <= len(extra):
        hid, hsz = struct.unpack_from("<HH", extra, p)
        data = extra[p + 4:p + 4 + hsz]
        if hid == 0x0001:  # ZIP64 extended information
            off = 0
            for key, val in fields.items():
                if val == 0xFFFFFFFF and off + 8 <= len(data):
                    out[key] = struct.unpack_from("<Q", data, off)[0]
                    off += 8
                elif val != 0xFFFFFFFF:
                    out[key] = val
        p += 4 + hsz
    return out

def discover_zip():
    """Return {name: {data_offset, size, usize, comp}} for the AVI zip."""
    if os.path.exists(META_CACHE):
        try:
            meta = json.load(open(META_CACHE))
            if time.time() - meta.get("checked", 0) < 7 * 86400:
                return meta["entries"]
        except Exception:
            pass
    size = _head_size(ZIP_URL)
    tail_len = 262144
    tail, _ = _http(ZIP_URL, size - tail_len, size - 1)
    eocd_pos = tail.rfind(b"PK\x05\x06")
    if eocd_pos < 0:
        raise RuntimeError("ZIP EOCD not found (file layout changed?)")
    sig, disk, cd_disk, n_disk, n_total, cd_size, cd_offset, comment_len = struct.unpack_from("<4s4H2LH", tail, eocd_pos)
    if cd_offset == 0xFFFFFFFF or cd_size == 0xFFFFFFFF:
        loc = tail.rfind(b"PK\x06\x07")
        if loc < 0:
            raise RuntimeError("ZIP64 locator not found")
        z64_off = struct.unpack_from("<Q", tail, loc + 8)[0]
        # fetch fixed ZIP64 EOCD
        z, _ = _http(ZIP_URL, z64_off, z64_off + 56 - 1)
        sig, size64, vermade, verneed, diskno, cddisk, ndisk, ntotal, cdsize, cdoff = struct.unpack_from("<4sQ2H2L4Q", z, 0)
        n_total, cd_size, cd_offset = ntotal, cdsize, cdoff
    cd, _ = _http(ZIP_URL, cd_offset, cd_offset + cd_size - 1)
    entries = []
    p = 0
    for _ in range(n_total):
        if cd[p:p + 4] != b"PK\x01\x02":
            raise RuntimeError("Bad central directory signature")
        (sig, vermade, verneed, flag, comp, mtime, mdate, crc, csize, usize, fnlen, extralen, clen,
         diskstart, iattr, eattr, loff) = struct.unpack_from("<4s6H3L5H2L", cd, p)
        name = cd[p + 46:p + 46 + fnlen].decode("utf-8", "replace")
        extra = cd[p + 46 + fnlen:p + 46 + fnlen + extralen]
        vals = _parse_extra(extra, {"usize": usize, "csize": csize, "loff": loff, "diskstart": diskstart})
        loff = vals.get("loff", loff)
        csize = vals.get("csize", csize)
        usize = vals.get("usize", usize)
        # local header -> data offset
        lh, _ = _http(ZIP_URL, loff, loff + 30 + 2048 - 1)
        (lsig, lver, lflag, lcomp, lmt, lmd, lcrc, lcsize, lusize, lfnlen, lextralen) = struct.unpack_from("<4s5H3L2H", lh, 0)
        data_offset = loff + 30 + lfnlen + lextralen
        entries.append({"name": name, "data_offset": data_offset, "csize": csize, "usize": usize,
                        "comp": lcomp, "local_header": loff})
        p += 46 + fnlen + extralen + clen
    out = {e["name"]: e for e in entries}
    os.makedirs(CACHE_DIR, exist_ok=True)
    json.dump({"checked": time.time(), "zip_size": size, "entries": out}, open(META_CACHE, "w"), indent=1)
    return out

# ---------- minimal Tabix / BIFF ----------
class Tabix:
    def __init__(self, zip_entries):
        self.gz = next(e for n, e in zip_entries.items()
                       if n.endswith(".tsv.gz") and not n.endswith(".tbi"))
        tbi = next(e for n, e in zip_entries.items() if n.endswith(".tbi"))
        self.tbi_meta = tbi
        self._ensure_tbi(tbi)
        self._parse_tbi()
        self.name2tid = {n: i for i, n in enumerate(self.names)}

    def _ensure_tbi(self, tbi):
        if os.path.exists(TBI_CACHE) and os.path.getsize(TBI_CACHE) > 5_000_000:
            return
        os.makedirs(CACHE_DIR, exist_ok=True)
        d, _ = _http(ZIP_URL, tbi["data_offset"], tbi["data_offset"] + tbi["csize"] - 1)
        i = d.find(b"\x1f\x8b\x08")
        if i >= 0:
            d = gzip.GzipFile(fileobj=io.BytesIO(d[i:])).read()
        if d[:4] != b"TBI\x01":
            raise RuntimeError("Downloaded index is not a TBI file")
        open(TBI_CACHE, "wb").write(d)

    def _parse_tbi(self):
        d = open(TBI_CACHE, "rb").read()
        self.n_ref = struct.unpack_from("<i", d, 4)[0]
        fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<iiiiiii", d, 8)
        self.names = [x.decode() for x in d[36:36 + l_nm].split(b"\x00") if x]
        off = 36 + l_nm
        self.refs = []
        for _ in range(self.n_ref):
            n_bin = struct.unpack_from("<i", d, off)[0]; off += 4
            bins = {}
            for _ in range(n_bin):
                b = struct.unpack_from("<I", d, off)[0]; off += 4
                n_chunk = struct.unpack_from("<i", d, off)[0]; off += 4
                bins[b] = [struct.unpack_from("<QQ", d, off + 16 * k) for k in range(n_chunk)]
                off += 16 * n_chunk
            n_intv = struct.unpack_from("<i", d, off)[0]; off += 4
            ioff = list(struct.unpack_from("<" + "Q" * n_intv, d, off)) if n_intv else []
            off += 8 * n_intv
            self.refs.append({"bins": bins, "ioff": ioff})

    def _range(self, start, end):
        d, _ = _http(ZIP_URL, self.gz["data_offset"] + start, self.gz["data_offset"] + end)
        return d

    @staticmethod
    def _bgzf(buf):
        off = 0
        while off + 18 <= len(buf):
            if buf[off:off + 2] != b"\x1f\x8b":
                break
            xlen = struct.unpack_from("<H", buf, off + 10)[0]
            bsize = None
            j = off + 12; end_extra = off + 12 + xlen
            while j + 4 <= end_extra:
                si1, si2, slen = buf[j], buf[j + 1], struct.unpack_from("<H", buf, j + 2)[0]
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack_from("<H", buf, j + 4)[0]; break
                j += 4 + slen
            if bsize is None:
                break
            blen = bsize + 1
            if off + blen > len(buf):
                break
            try:
                data = gzip.GzipFile(fileobj=io.BytesIO(buf[off:off + blen])).read()
            except Exception:
                break
            yield off, blen, data
            off += blen

    @staticmethod
    def _reg2bins(beg, end):
        if beg >= end:
            return set()
        end = min(end, 1 << 29) - 1
        bins = {0}
        for start_shift, base in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)):
            lo = base + (beg >> start_shift); hi = base + (end >> start_shift)
            for k in range(lo, hi + 1):
                bins.add(k)
        return bins

    def fetch(self, chrom, start, end):
        """Rows in 0-based half-open [start, end)."""
        tid = self.name2tid.get(chrom)
        if tid is None:
            return []
        ref = self.refs[tid]
        min_off = 0
        ioff = ref["ioff"]
        if ioff and (start >> 14) < len(ioff):
            min_off = ioff[start >> 14]
        chunks = set()
        for b in self._reg2bins(start, end):
            for beg, endv in ref["bins"].get(b, []):
                if endv > min_off:
                    chunks.add((max(beg, min_off), endv))
        merged = []
        for a, b in sorted(chunks):
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        rows = []
        total = self.gz["csize"]
        for vbeg, vend in merged:
            block_start = vbeg >> 16
            u0 = vbeg & 0xFFFF
            tail = ""
            while block_start <= vend >> 16:
                comp = self._range(block_start, min(block_start + 262144, total) - 1)
                blocks = list(self._bgzf(comp))
                if not blocks:
                    break
                for boff, blen, data in blocks:
                    text = data.decode("utf-8", "replace")
                    if u0:
                        if boff == 0:
                            text = text[u0:]
                            u0 = 0
                        else:
                            continue
                    text = tail + text
                    lines = text.split("\n")
                    tail = lines.pop()
                    for line in lines:
                        if not line or line.startswith("#"):
                            continue
                        f = line.split("\t")
                        try:
                            pos = int(f[1])
                        except Exception:
                            continue
                        if pos > end:
                            return rows
                        if pos >= start + 1:
                            rows.append(line)
                last_off, last_len, _ = blocks[-1]
                block_start = block_start + last_off + last_len
        return rows

    def lookup(self, chrom, pos, ref, alt):
        for line in self.fetch(chrom, pos - 1, pos):
            f = line.split("\t")
            if f[0] == chrom and int(f[1]) == pos and f[2] == ref and f[3] == alt:
                raw = float(f[4]); phred = float(f[5])
                return {"raw_score": raw, "phred": phred,
                        "avi_phred": phred, "avi_quantile": 10 ** (-phred / 10)}
        return None

# ---------- CLI ----------
def parse_variant(s):
    s = s.strip().replace(" ", "")
    if ":" not in s or ">" not in s:
        raise ValueError(f"bad variant: {s!r}; expected chr:pos:ref>alt")
    chrom, pos, alleles = s.split(":")
    ref, alt = alleles.split(">")
    return chrom, int(pos), ref.upper(), alt.upper()

def main():
    ap = argparse.ArgumentParser(description="AlphaGenome AVI public Tabix client (no API key)")
    ap.add_argument("variants", nargs="*", help="chr:pos:ref>alt (GRCh38)")
    ap.add_argument("--input_file", help="one variant per line")
    ap.add_argument("--format", choices=["tsv", "json"], default="tsv")
    ap.add_argument("-o", "--output", help="output file (default stdout)")
    args = ap.parse_args()
    vs = list(args.variants)
    if args.input_file:
        vs += [l.strip() for l in open(args.input_file) if l.strip() and not l.startswith("#")]
    if not vs:
        ap.error("give variants or --input_file")
    entries = discover_zip()
    tb = Tabix(entries)
    out = []
    for i, s in enumerate(vs, 1):
        try:
            chrom, pos, ref, alt = parse_variant(s)
            r = tb.lookup(chrom, pos, ref, alt)
            rec = {"variant": s, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
            if r:
                rec.update(r)
            else:
                rec["missing"] = True
            print(f"[{i}/{len(vs)}] {s} -> {r}", file=sys.stderr)
        except Exception as e:  # noqa: BLE001
            rec = {"variant": s, "error": f"{type(e).__name__}: {e}"}
            print(f"[{i}/{len(vs)}] {s} -> ERROR {e}", file=sys.stderr)
        out.append(rec)
    if args.format == "json":
        text = json.dumps(out if len(out) > 1 else out[0], ensure_ascii=False, indent=1)
    else:
        cols = ["variant", "raw_score", "avi_phred", "avi_quantile", "missing", "error"]
        lines = ["\t".join(cols)]
        for r in out:
            lines.append("\t".join(str(r.get(c, "")) for c in cols))
        text = "\n".join(lines) + "\n"
    if args.output:
        open(args.output, "w", encoding="utf-8").write(text)
        print(f"WROTE {args.output}", file=sys.stderr)
    else:
        print(text)

if __name__ == "__main__":
    main()
