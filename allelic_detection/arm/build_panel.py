"""Build a chromosome-arm panel from population VCF, GTF, FASTA and UCSC cytoBand."""

import argparse
import csv
import gzip
import re
from collections import defaultdict
from itertools import groupby

import pysam

from .result_files import directory_output


def lines(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


class Intervals:
    """Small bin index for overlapping genes and masks, using 0-based half-open intervals."""

    def __init__(self):
        self.bins = defaultdict(set)

    def add(self, chrom, start, end, value):
        for b in range(start // 16384, (end - 1) // 16384 + 1):
            self.bins[chrom, b].add((start, end, value))

    def at(self, chrom, pos):
        return {
            v
            for start, end, v in self.bins.get((chrom, pos // 16384), ())
            if start <= pos < end
        }


def gtf_rows(path, chroms):
    with lines(path) as file:
        for line in file:
            if line.startswith("#"):
                continue
            c, _, kind, left, right, _, strand, _, attrs = line.rstrip().split("\t")
            if c in chroms and kind.lower() in {
                "exon",
                "cds",
                "utr",
                "three_prime_utr",
            }:
                tags = dict(re.findall(r'(\w+) "([^"]+)"', attrs))
                yield c, kind.lower(), int(left) - 1, int(right), strand, tags


def annotations(path, chroms):
    exon, utr = Intervals(), Intervals()
    cds = {}
    for c, kind, start, end, strand, tags in gtf_rows(path, chroms):
        gene, tx = tags["gene_id"], tags.get("transcript_id")
        if kind == "exon":
            exon.add(c, start, end, gene)
        elif kind == "cds" and tx:
            a, b = cds.get(tx, (start, end))
            cds[tx] = min(a, start), max(b, end)
    for c, kind, start, end, strand, tags in gtf_rows(path, chroms):
        if kind == "utr":
            span = cds.get(tags.get("transcript_id"))
            if not span:
                continue
            if strand == "+":
                start = max(start, span[1])
            else:
                end = min(end, span[0])
        elif kind != "three_prime_utr":
            continue
        if start < end:
            utr.add(c, start, end, tags["gene_id"])
    return exon, utr


def mask(path, chroms):
    idx = Intervals()
    if path:
        with lines(path) as file:
            for line in file:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c, start, end = line.split()[:3]
                if c in chroms:
                    idx.add(c, int(start), int(end), True)
    return idx


def arm_bounds(path, chroms, fasta):
    groups = defaultdict(list)
    with lines(path) as file:
        for line in file:
            if line.startswith("#"):
                continue
            c, start, end, band, stain = line.rstrip("\r\n").split("\t")[:5]
            if c in chroms and band:
                groups[c].append((int(start), int(end), band[0], stain))
    out = {}
    for c in chroms:
        rows = sorted(groups[c])
        if not rows or rows[0][0] != 0 or rows[-1][1] != fasta.get_reference_length(c):
            raise ValueError(f"cytoband/FASTA length mismatch on {c}")
        for arm in ("p", "q"):
            spans = [
                (a, b) for a, b, side, stain in rows if side == arm and stain != "acen"
            ]
            if spans:
                out[c, arm] = min(a for a, b in spans), max(b for a, b in spans)
    return out


def insert_dna(rows, a):
    by_key = {(r["chrom"], r["pos"], r["ref"], r["alt"]): r for r in rows}
    with pysam.VariantFile(a.dna_vcf) as vcf:
        if a.sample not in vcf.header.samples:
            raise ValueError("DNA sample missing from VCF header")
        for chrom in a.chrom:
            for v in vcf.fetch(chrom):
                if len(v.alts or ()) != 1 or list(v.filter) != ["PASS"]:
                    continue
                row = by_key.get((chrom, v.pos, v.ref, v.alts[0]))
                if row is None:
                    continue
                g = v.samples[a.sample]
                gt = g.get("GT", ())
                if (
                    gt
                    and None not in gt
                    and set(gt) == {0, 1}
                    and (g.get("GQ") or 0) >= a.gq
                ):
                    row["dna_het"] = 1


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("vcf", "gtf", "fasta", "cytoband", "out"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--chrom", nargs="+", required=True)
    p.add_argument("--maf", type=float, default=0.10)
    p.add_argument("--feature", choices=["exon", "utr3"], default="exon")
    p.add_argument("--include-bed")
    p.add_argument("--exclude-bed")
    p.add_argument(
        "--dna-vcf", help="indexed variant calls in the same chrom naming scheme"
    )
    p.add_argument("--sample")
    p.add_argument("--gq", type=int, default=20)
    a = p.parse_args(argv)
    if (
        bool(a.dna_vcf) != bool(a.sample)
        or not 0 <= a.maf <= 0.5
        or len(set(a.chrom)) != len(a.chrom)
    ):
        p.error("check --dna-vcf/--sample, MAF and unique contigs")
    fa = pysam.FastaFile(a.fasta)
    bounds = arm_bounds(a.cytoband, a.chrom, fa)
    exon, utr = annotations(a.gtf, a.chrom)
    include, exclude = mask(a.include_bed, a.chrom), mask(a.exclude_bed, a.chrom)
    rows = []
    last_position = {}
    totals = defaultdict(int)
    with lines(a.vcf) as file:
        seq = (
            line.rstrip().split("\t", 8) for line in file if not line.startswith("#")
        )
        # A coordinate-sorted sites VCF allows split multiallelic coordinates to be discarded together.
        for (c, pos), variants in groupby(seq, key=lambda v: (v[0], v[1])):
            if c not in a.chrom:
                continue
            if int(pos) <= last_position.get(c, 0):
                raise ValueError(f"population VCF is unsorted on {c}:{pos}")
            last_position[c] = int(pos)
            v = next(variants)
            if next(variants, None) is not None:
                continue
            ref, alt = v[3:5]
            if (
                len(ref) != 1
                or len(alt) != 1
                or ref not in "ACGT"
                or alt not in "ACGT"
                or ref == alt
                or v[6] not in ("PASS", ".")
            ):
                continue
            match = re.search(r"(?:^|;)AF=([^;]+)", v[7])
            if not match or match[1] == ".":
                continue
            af = float(match[1])
            if not a.maf <= af <= 1 - a.maf:
                continue
            i = int(pos) - 1
            arm = next(
                (
                    s
                    for s in ("p", "q")
                    if (c, s) in bounds and bounds[c, s][0] <= i < bounds[c, s][1]
                ),
                None,
            )
            genes = exon.at(c, i)
            if (
                not arm
                or len(genes) != 1
                or exclude.at(c, i)
                or (a.include_bed and not include.at(c, i))
            ):
                continue
            gene = genes.pop()
            feature = "utr3" if gene in utr.at(c, i) else "other_exon"
            if a.feature == "utr3" and feature != "utr3":
                continue
            observed = fa.fetch(c, i, i + 1).upper()
            if observed == "N":
                continue
            if observed != ref:
                raise ValueError(
                    f"REF differs from alignment FASTA at {c}:{pos}, check assembly/VCF"
                )
            totals[c, arm] += 1
            rows.append(
                dict(
                    chrom=c,
                    arm=arm,
                    pos=i + 1,
                    ref=ref,
                    alt=alt,
                    gene=gene,
                    feature=feature,
                    pop_af=af,
                    dna_het=0 if a.dna_vcf else ".",
                )
            )
    if not rows:
        raise ValueError("no markers; check contig names, AF, masks and annotation")
    if a.dna_vcf:
        insert_dna(rows, a)
    with directory_output(a.out) as out:
        with (out / "sites.tsv").open("w") as f:
            w = csv.DictWriter(
                f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            w.writerows(rows)
        with (out / "arms.tsv").open("w") as f:
            print(
                "chrom",
                "arm",
                "start0",
                "end0",
                "chrom_length",
                "panel_sites",
                sep="\t",
                file=f,
            )
            for (c, arm), (start, end) in bounds.items():
                print(
                    c,
                    arm,
                    start,
                    end,
                    fa.get_reference_length(c),
                    totals[c, arm],
                    sep="\t",
                    file=f,
                )


if __name__ == "__main__":
    main()
