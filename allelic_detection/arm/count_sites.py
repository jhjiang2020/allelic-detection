"""Count independent fragments or cell/UMI molecules at exonic genomic SNVs."""

import argparse
import bisect
import csv
import zlib
from collections import Counter
from itertools import groupby
from pathlib import Path

import pysam

from .result_files import table_output


def read_table(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def count_window(bam, chrom, pos, markers, a, barcodes):
    counts = [
        "ref_n",
        "alt_n",
        "other_n",
        "conflict_n",
        "discover_ref",
        "discover_alt",
        "discover_other",
        "test_ref",
        "test_alt",
        "test_other",
        "saturated",
        "alt_fraction",
    ]
    calls = [{} for m in markers]
    saturated = set()
    for read in bam.fetch(chrom, pos[0], pos[-1] + 1):
        # UMI pipelines can mark PCR copies. Retain those reads for molecule agreement.
        flags = 0x4 | 0x100 | 0x200 | 0x800 | (0 if barcodes is not None else 0x400)
        if read.flag & flags or read.mapping_quality < a.mapq:
            continue
        if any(read.has_tag(tag) and read.get_tag(tag) == 1 for tag in ("mm", "MM")):
            continue
        if read.has_tag("NH") and read.get_tag("NH") != 1:
            continue
        if (
            read.mapping_quality == 255
            and not a.cellranger_mapq
            and not (read.has_tag("NH") and read.get_tag("NH") == 1)
        ):
            continue
        if a.wasp and (not read.has_tag("vW") or read.get_tag("vW") != 1):
            continue
        if barcodes is not None:
            if (
                not read.has_tag("CB")
                or not read.has_tag("UB")
                or read.get_tag("CB") not in barcodes
            ):
                continue
            key = (read.get_tag("CB"), read.get_tag("UB"))
        else:
            if not read.query_name:
                continue
            key = (read.get_tag("RG") if read.has_tag("RG") else "", read.query_name)
        genomic = read.reference_start
        query = 0
        j = bisect.bisect_left(pos, genomic)
        if j == len(pos) or pos[j] >= read.reference_end:
            continue
        seq, qual = read.query_sequence, read.query_qualities
        if seq is None or qual is None:
            continue
        for op, n in read.cigartuples:
            if op in (0, 7, 8):
                end = genomic + n
                while j < len(pos) and pos[j] < end:
                    offset = query + pos[j] - genomic
                    if j not in saturated and a.baseq <= qual[offset] < 255:
                        base = seq[offset].upper()
                        previous = calls[j].get(key, base)
                        calls[j][key] = base if previous == base else "conflict"
                        if len(calls[j]) > a.max_units:
                            calls[j].clear()
                            saturated.add(j)
                    j += 1
                query += n
                genomic = end
            elif op in (2, 3):
                genomic += n
                j = bisect.bisect_left(pos, genomic, j)
            elif op in (1, 4):
                query += n
            if j == len(pos):
                break
    for j, (m, units) in enumerate(zip(markers, calls)):
        out = Counter(dict.fromkeys(counts, 0))
        for key, base in units.items():
            tag = "ref" if base == m["ref"] else "alt" if base == m["alt"] else "other"
            if base == "conflict":
                out["conflict_n"] += 1
                continue
            # The same unit stays in the same partition at every site.
            split = "test" if zlib.crc32("\x1f".join(key).encode()) & 1 else "discover"
            out[split + "_" + tag] += 1
            out[tag + "_n"] += 1
        depth = out["ref_n"] + out["alt_n"]
        out["alt_fraction"] = round(out["alt_n"] / depth, 5) if depth else "."
        out["saturated"] = int(j in saturated)
        yield dict(out)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("panel", "bam", "fasta", "out"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--mapq", type=int, default=30)
    p.add_argument("--baseq", type=int, default=25)
    p.add_argument("--max-units", type=int, default=20000)
    p.add_argument(
        "--barcodes",
        help="barcodes in this donor and cell type, one per line; requires CB/UB",
    )
    p.add_argument(
        "--cellranger-mapq",
        action="store_true",
        help="accept MAPQ 255 without NH in a verified Cell Ranger GEX BAM with rescue tags preserved",
    )
    p.add_argument("--wasp", action="store_true", help="require STAR vW:i:1")
    a = p.parse_args(argv)
    if a.cellranger_mapq and not a.barcodes:
        p.error("--cellranger-mapq requires a cell barcode selection")
    if min(a.mapq, a.baseq) < 0 or a.max_units < 1:
        p.error("invalid quality threshold or molecule limit")
    panel = Path(a.panel)
    if "://" in a.bam:
        p.error("arm counting requires a locally staged, indexed alignment")
    with (panel / "sites.tsv").open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        site_fields = reader.fieldnames
        sites = list(reader)
    arms = read_table(panel / "arms.tsv")
    with (
        pysam.FastaFile(a.fasta) as fa,
        pysam.AlignmentFile(
            a.bam, reference_filename=a.fasta, require_index=True
        ) as bam,
    ):
        barcodes = None
        if a.barcodes:
            barcodes = set(Path(a.barcodes).read_text().splitlines()) - {""}
            if not barcodes:
                p.error("empty barcode list")
        for arm in arms:
            chrom = arm["chrom"]
            if fa.get_reference_length(chrom) != int(
                arm["chrom_length"]
            ) or bam.get_reference_length(chrom) != int(arm["chrom_length"]):
                p.error(f"contig length mismatch at {chrom}")
        counts = [
            "ref_n",
            "alt_n",
            "other_n",
            "conflict_n",
            "discover_ref",
            "discover_alt",
            "discover_other",
            "test_ref",
            "test_alt",
            "test_other",
            "saturated",
            "alt_fraction",
        ]
        # Keep adjacent sites in one random-access request. Each site belongs to one window.
        sites.sort(key=lambda r: (r["chrom"], int(r["pos"])))
        rows = groupby(sites, key=lambda r: (r["chrom"], (int(r["pos"]) - 1) // 100000))
        with table_output(a.out) as f:
            w = csv.DictWriter(
                f, [*site_fields, *counts], delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            for (chrom, _), window in rows:
                markers = list(window)
                pos = [int(m["pos"]) - 1 for m in markers]
                if len(set(pos)) != len(pos):
                    raise ValueError("duplicate site in panel")
                for i, m in zip(pos, markers):
                    if fa.fetch(chrom, i, i + 1).upper() != m["ref"]:
                        raise ValueError(
                            f"BAM reference FASTA mismatch at {chrom}:{i + 1}"
                        )
                for m, out in zip(
                    markers, count_window(bam, chrom, pos, markers, a, barcodes)
                ):
                    w.writerow({**m, **out})


if __name__ == "__main__":
    main()
