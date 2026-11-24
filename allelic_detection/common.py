"""Manifest, target and reference validation shared by the workflows."""

import csv
import hashlib
import json
from pathlib import Path

import pysam


def digest(obj):
    data = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def asset(base, name):
    if "://" in str(name):
        raise ValueError("expected a local file")
    return Path(base) / name


def manifest(path):
    m = read_json(path)
    if m.get("schema") != 1 or m.get("mode") not in ("focal", "arms"):
        raise ValueError("expected schema 1 and mode focal or arms")
    seen = set()
    for lib in m["libraries"]:
        run = lib["run"]
        if not run or run in seen or lib["assay"] not in ("ATAC", "RNA", "ChIP"):
            raise ValueError("invalid or repeated library")
        seen.add(run)
        if m["mode"] == "arms" and lib["assay"] != "RNA":
            raise ValueError("arm dosage requires RNA")
    if not seen:
        raise ValueError("no libraries")
    return m, Path(path).resolve().parent


def target(m, base):
    v = m["variant"]
    pos = v["pos"]
    if (
        type(pos) is not int
        or pos < 1
        or not v["chrom"]
        or not v["assembly"]
        or v["ref"] not in list("ACGT")
        or v["alt"] not in list("ACGT")
        or v["ref"] == v["alt"]
    ):
        raise ValueError("expected a 1-based biallelic SNV")
    cfg = m["reference"]
    if v["assembly"] != cfg["assembly"]:
        raise ValueError("variant/reference assembly mismatch")
    if "fasta" in cfg:
        with pysam.FastaFile(str(asset(base, cfg["fasta"]))) as fa:
            length = fa.get_reference_length(v["chrom"])
            start = max(1, pos - 30)
            seq = fa.fetch(v["chrom"], start - 1, min(length, pos + 30)).upper()
    else:
        window = read_json(asset(base, cfg["window"]))
        if window["assembly"] != v["assembly"] or window["chrom"] != v["chrom"]:
            raise ValueError("reference window has different coordinates")
        start, length, seq = (
            window["start1"],
            window["contig_length"],
            window["sequence"].upper(),
        )
        if start < 1 or start + len(seq) - 1 > length:
            raise ValueError("invalid reference window")
    i = pos - start
    if not 0 <= i < len(seq) or seq[i] != v["ref"]:
        raise ValueError("reference base mismatch")
    context = seq[i - 30 : i + 31] if i >= 30 and i + 31 <= len(seq) else ""
    return length, context


def tsv(path, rows, fields):
    with path.open("x") as f:
        out = csv.DictWriter(
            f, fields, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        out.writeheader()
        out.writerows(rows)
