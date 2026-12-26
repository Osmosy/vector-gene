"""Чтение участков из BGZF-файла с индексом .tbi: локально или по HTTP Range, без внешних программ.

Нужно, чтобы взять из эталонной панели несколько сотен позиций и не скачивать её целиком.
"""

from __future__ import annotations

import gzip
import struct
import time
import urllib.request
import zlib
from pathlib import Path
from typing import Iterator

MAX_SPAN = 1 << 29
LEVELS = ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681))


def fetch_url(url: str, start: int | None = None, end: int | None = None, retries: int = 3) -> bytes:
    headers = {"User-Agent": "vector-gene/2.2"}
    if start is not None:
        headers["Range"] = f"bytes={start}-{end}"
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=120) as r:
                if start is not None and r.status != 206:
                    raise OSError(f"{url}: сервер не поддерживает чтение по частям")
                return r.read()
        except OSError:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))
    raise AssertionError


def bins_for(beg: int, end: int) -> list[int]:
    """Номера корзин индекса для полуинтервала [beg, end), координаты с нуля."""
    out = [0]
    for shift, first in LEVELS:
        out += range(first + (beg >> shift), first + ((end - 1) >> shift) + 1)
    return out


def inflate(data: bytes, start: int = 0) -> Iterator[tuple[int, bytes]]:
    """Блоки BGZF подряд: (смещение блока от начала data, распакованное содержимое)."""
    pos = start
    while pos + 18 <= len(data):
        if data[pos:pos + 2] != b"\x1f\x8b":
            raise ValueError("ожидался блок BGZF")
        extra = struct.unpack_from("<H", data, pos + 10)[0]
        size, p = None, pos + 12
        while p < pos + 12 + extra:
            tag, length = data[p:p + 2], struct.unpack_from("<H", data, p + 2)[0]
            if tag == b"BC":
                size = struct.unpack_from("<H", data, p + 4)[0] + 1
            p += 4 + length
        if size is None:
            raise ValueError("блок без размера: это обычный gzip, а не BGZF")
        if pos + size > len(data):
            return
        yield pos, zlib.decompress(data[pos + 12 + extra:pos + size - 8], -15)
        pos += size


class Tabix:
    """Файл с индексом рядом (<файл>.tbi). Индекс удалённого файла сохраняется в cache."""

    def __init__(self, source: str | Path, cache: Path | None = None):
        self.source = str(source)
        self.remote = self.source.startswith(("http://", "https://"))
        if self.remote:
            local = cache / (self.source.rsplit("/", 1)[1] + ".tbi") if cache else None
            if local and local.is_file():
                raw = local.read_bytes()
            else:
                raw = fetch_url(self.source + ".tbi")
                if local:
                    local.parent.mkdir(parents=True, exist_ok=True)
                    local.write_bytes(raw)
        else:
            raw = Path(self.source + ".tbi").read_bytes()
        self._parse(gzip.decompress(raw))

    def _parse(self, d: bytes) -> None:
        if d[:4] != b"TBI\x01":
            raise ValueError("это не индекс .tbi")
        n_ref, _, self.col_seq, self.col_beg, self.col_end, _, _, l_nm = struct.unpack_from("<8i", d, 4)
        names = [x.decode() for x in d[36:36 + l_nm].split(b"\0")[:-1]]
        off, self.refs = 36 + l_nm, {}
        for i in range(n_ref):
            bins = {}
            n_bin = struct.unpack_from("<i", d, off)[0]
            off += 4
            for _ in range(n_bin):
                number, n_chunk = struct.unpack_from("<Ii", d, off)
                off += 8
                bins[number] = [struct.unpack_from("<QQ", d, off + 16 * k) for k in range(n_chunk)]
                off += 16 * n_chunk
            n_intv = struct.unpack_from("<i", d, off)[0]
            linear = struct.unpack_from(f"<{n_intv}Q", d, off + 4)
            off += 4 + 8 * n_intv
            self.refs[names[i]] = (bins, linear)

    def _read(self, start: int, end: int) -> bytes:
        if self.remote:
            return fetch_url(self.source, start, end - 1)
        with open(self.source, "rb") as fh:
            fh.seek(start)
            return fh.read(end - start)

    def query(self, chrom: str, beg: int, end: int) -> Iterator[list[str]]:
        """Строки, у которых позиция начала попадает в [beg, end], координаты с единицы."""
        name = next((n for n in (chrom, "chr" + chrom, chrom.removeprefix("chr")) if n in self.refs), None)
        if name is None:
            return
        bins, linear = self.refs[name]
        # Запись может начинаться раньше beg (длинная делеция): минимальное смещение даёт линейный индекс.
        window = min((beg - 1) >> 14, len(linear) - 1)
        floor = linear[window] if linear and window >= 0 else 0
        chunks = sorted((max(a, floor), b) for n in bins_for(beg - 1, min(end, MAX_SPAN))
                        for a, b in bins.get(n, ()) if b > floor)
        merged: list[list[int]] = []
        for a, b in chunks:
            if merged and a >> 16 <= merged[-1][1] >> 16:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        for a, b in merged:
            # Последний блок занимает не больше 64 КБ, поэтому читаем с запасом.
            data = self._read(a >> 16, (b >> 16) + 65536)
            tail, skip = b"", a & 0xFFFF
            for offset, block in inflate(data):
                here = (a >> 16) + offset
                if here > b >> 16:
                    break
                lines = (tail + block[skip:]).split(b"\n")
                skip, tail = 0, lines.pop()
                for line in lines:
                    if not line or line.startswith(b"#"):
                        continue
                    head = line.split(b"\t", max(self.col_seq, self.col_beg))
                    pos = int(head[self.col_beg - 1])
                    if pos > end:
                        return
                    if pos >= beg and head[self.col_seq - 1].decode() == name:
                        yield line.decode().split("\t")
