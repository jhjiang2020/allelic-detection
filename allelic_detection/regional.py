"""Retrieve BAM header and indexed BGZF chunks with a hard HTTP byte budget."""

import gzip
import io
import re
import struct
import urllib.request
from urllib.parse import urlparse

import pysam

from .ld_proxies import _ssl_context


class RangeSource:
    def __init__(self, limit):
        self.remaining = limit
        self.transferred = 0
        self.sizes = {}

    def get(self, url, lo, hi):
        if urlparse(url).scheme != "https" or lo < 0 or hi < lo:
            raise ValueError("expected an HTTPS byte range")
        if url in self.sizes:
            hi = min(hi, self.sizes[url] - 1)
        if hi < lo or hi - lo + 1 > self.remaining:
            raise ValueError("regional byte budget or object bounds exceeded")
        req = urllib.request.Request(
            url, headers={"Range": f"bytes={lo}-{hi}", "Accept-Encoding": "identity"}
        )
        with urllib.request.urlopen(req, context=_ssl_context(), timeout=45) as res:
            match = re.fullmatch(
                r"bytes (\d+)-(\d+)/(\d+)", res.headers.get("Content-Range", "")
            )
            if res.status != 206 or not match:
                raise ValueError("server did not honor the range request")
            first, last, size = map(int, match.groups())
            if (first, last) != (lo, min(hi, size - 1)) or self.sizes.setdefault(
                url, size
            ) != size:
                raise ValueError("inconsistent HTTP range or object size")
            data = res.read(last - first + 2)
            self.transferred += len(data)
            self.remaining -= len(data)
            if len(data) != last - first + 1:
                raise ValueError("truncated or overlong range")
            return data


def chunks(index, tid, pos):
    """BAI bins for a single zero-based position, clipped against its linear index."""
    if pos >= (1 << 29):
        raise ValueError("position exceeds BAI coordinates")
    stream = io.BytesIO(index)

    def i32():
        return struct.unpack("<i", stream.read(4))[0]

    if stream.read(4) != b"BAI\x01" or tid >= i32():
        raise ValueError("invalid BAM index or reference id")
    bins = {
        0,
        *(
            offset + (pos >> shift)
            for offset, shift in [(1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)]
        ),
    }
    for ref_id in range(tid + 1):
        found = []
        for _ in range(i32()):
            number, count = struct.unpack("<Ii", stream.read(8))
            if count < 0:
                raise ValueError("invalid BAI chunk count")
            if ref_id == tid and number in bins:
                found.extend(struct.iter_unpack("<QQ", stream.read(16 * count)))
            else:
                stream.seek(16 * count, 1)
        n = i32()
        if ref_id == tid:
            offsets = struct.unpack(f"<{n}Q", stream.read(8 * n))
        else:
            stream.seek(8 * n, 1)
    floor = offsets[pos >> 14] if pos >> 14 < len(offsets) else 0
    merged = []
    for a, b in sorted((max(a, floor), b) for a, b in found if b > floor):
        if a >= b:
            continue
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    return merged


def blocks(data):
    offset = 0
    while offset + 18 <= len(data):
        if (
            data[offset : offset + 4] != b"\x1f\x8b\x08\x04"
            or data[offset + 12 : offset + 16] != b"BC\x02\x00"
        ):
            raise ValueError("expected BGZF BAM data")
        n = struct.unpack_from("<H", data, offset + 16)[0] + 1
        if offset + n > len(data):
            break
        yield offset, gzip.decompress(data[offset : offset + n])
        offset += n


def header(data):
    """Return the complete binary BAM header and its native contig names."""
    if len(data) < 8:
        return
    if data[:4] != b"BAM\x01":
        raise ValueError("expected BAM header")
    i = 8 + struct.unpack_from("<I", data, 4)[0]
    if i + 4 > len(data):
        return
    n = struct.unpack_from("<I", data, i)[0]
    i += 4
    names = []
    for _ in range(n):
        if i + 4 > len(data):
            return
        size = struct.unpack_from("<I", data, i)[0]
        if size < 1 or i + 8 + size > len(data):
            return
        names.append(data[i + 4 : i + 3 + size].decode())
        i += size + 8
    return data[:i], names


def materialize(bam, bai, chrom, pos, path, source):
    """Write an indexed candidate BAM. The caller performs the exact interval fetch."""
    # Probe sizes before requesting more. A 200 response is closed without reading its body.
    source.get(bai, 0, 0)
    index = source.get(bai, 0, source.sizes[bai] - 1)
    compressed = bytearray()
    parsed = None
    while parsed is None:
        compressed.extend(source.get(bam, len(compressed), len(compressed) + 65535))
        parsed = header(b"".join(raw for _, raw in blocks(compressed)))
        if parsed is None and len(compressed) >= source.sizes[bam]:
            raise ValueError("incomplete BAM header")
    prefix, names = parsed
    tid = names.index(chrom)
    with pysam.BGZFile(str(path), "wb") as out:
        out.write(prefix)
        for a, b in chunks(index, tid, pos - 1):
            first, last = a >> 16, b >> 16
            data = source.get(bam, first, last + 65535 if b & 65535 else last - 1)
            complete = False
            for relative, raw in blocks(data):
                block = first + relative
                start = (a & 65535) if block == first else 0
                end = (b & 65535) if block == last else len(raw)
                if block <= last:
                    out.write(raw[start:end])
                if block == last:
                    if end > len(raw):
                        raise ValueError("BAI virtual offset exceeds BGZF block")
                    complete = True
                    break
                # A virtual offset at the next block boundary excludes that block.
                n = struct.unpack_from("<H", data, relative + 16)[0] + 1
                if block + n == last and (b & 65535) == 0:
                    complete = True
                    break
            if not complete:
                raise ValueError("incomplete indexed BAM chunk")
    pysam.index(str(path))
