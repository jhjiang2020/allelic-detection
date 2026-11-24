"""Variant-bound, strand-independent evidence from precomputed hits or local unitigs."""

import csv
import gzip
import shutil
import subprocess
import tempfile
from collections import Counter
from contextlib import contextmanager

from .common import asset, digest, read_json

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def probe_key(v, context):
    return digest(
        {
            "assembly": v["assembly"],
            "chrom": v["chrom"],
            "pos": v["pos"],
            "ref": v["ref"],
            "alt": v["alt"],
            "context": context,
            "k": 31,
        }
    )


def canonical(word):
    return min(word, word.translate(COMPLEMENT)[::-1])


def probes(v, context):
    if len(context) != 61 or set(context) - set("ACGT") or context[30] != v["ref"]:
        raise ValueError(
            "need 30 verified flank bases on each side for the k-mer screen"
        )
    alleles = [context, context[:30] + v["alt"] + context[31:]]
    groups = [Counter(canonical(seq[i : i + 31]) for i in range(31)) for seq in alleles]
    for word in groups[0].keys() & groups[1].keys():
        for group in groups:
            del group[word]
    return groups


@contextmanager
def fasta_text(path):
    if str(path).endswith(".zst"):
        with subprocess.Popen(
            ["zstd", "-dc", "--", str(path)], stdout=subprocess.PIPE, text=True
        ) as proc:
            try:
                yield proc.stdout
            finally:
                proc.stdout.close()
            if proc.wait():
                raise ValueError("failed to decompress unitig FASTA")
    else:
        op = gzip.open if str(path).endswith(".gz") else open
        with op(path, "rt") as stream:
            yield stream


def scan_unitigs(path, groups):
    """Read one cached FASTA. Carry 30 bases across lines, never across unitigs."""
    found = [set(), set()]
    with fasta_text(path) as stream:
        tail = ""
        started = False
        for line in stream:
            if line.startswith(">"):
                if (started and not tail) or not line[1:].strip():
                    raise ValueError("empty FASTA record or label")
                started, tail = True, ""
                continue
            if not line.strip():
                continue
            if not started:
                raise ValueError("expected unitig FASTA")
            seq = tail + line.strip().upper()
            for i in range(len(seq) - 30):
                word = canonical(seq[i : i + 31])
                for group, hits in zip(groups, found):
                    if word in group:
                        hits.add(word)
            tail = seq[-30:]
    if not started or not tail:
        raise ValueError("incomplete unitig FASTA")
    return [sum(group[word] for word in hits) for group, hits in zip(groups, found)]


def scan_native(path, executable, context, alternate):
    """Run the original compiled scanner on a local FASTA stream and union its offsets."""
    offsets = [set(), set()]
    with tempfile.TemporaryFile(mode="w+") as matches, fasta_text(path) as reads:
        with subprocess.Popen(
            [str(executable), context, alternate],
            stdin=subprocess.PIPE,
            stdout=matches,
            text=True,
        ) as proc:
            try:
                shutil.copyfileobj(reads, proc.stdin, 1 << 20)
            finally:
                proc.stdin.close()
            if proc.wait():
                raise ValueError("unitig scanner failed")
        matches.seek(0)
        rows = csv.DictReader(matches, delimiter="\t")
        if not {"ref_windows", "alt_windows"} <= set(rows.fieldnames or []):
            raise ValueError("unexpected native scanner output")
        for row in rows:
            for group, field in zip(offsets, ("ref_windows", "alt_windows")):
                group.update(int(x) for x in row[field].split(",") if x)
    return [len(group) for group in offsets]


def evidence(lib, base, v, context, hosted=None, scanner=None):
    src = lib.get("kmer") or ({"hosted": hosted} if hosted else None)
    if not src:
        return {"status": "kmer_unavailable"}
    groups = probes(v, context)
    if not all(groups):
        return {"status": "kmer_uninformative"}
    if "hosted" in src:
        entry = read_json(asset(base, src["hosted"]))
        if entry["probe_key"] != probe_key(v, context):
            raise ValueError("hosted evidence belongs to another variant")
        values = entry["coverage"].get(lib["run"], [None, None])
        if len(values) != 2 or any(x is not None and not 0 <= x <= 1 for x in values):
            raise ValueError("invalid coverage fractions")
        return dict(
            status="kmer_hit" if any(values) else "kmer_unavailable",
            method="hosted_export",
            ref_coverage=values[0],
            alt_coverage=values[1],
            probe_key=entry["probe_key"],
        )
    if "unitigs" in src:
        path = asset(base, src["unitigs"])
        counts = (
            scan_native(path, scanner, context, v["alt"])
            if scanner
            else scan_unitigs(path, groups)
        )
        method = "cached_unitig_fasta"
        extra = {}
    else:
        entry = read_json(asset(base, src["hits"]))
        if entry["run"] != lib["run"] or entry["probe_key"] != probe_key(v, context):
            raise ValueError("k-mer evidence belongs to another run or variant")
        counts = [entry["ref_windows"], entry["alt_windows"]]
        if any(type(n) is not int or not 0 <= n <= 31 for n in counts):
            raise ValueError("invalid window count")
        method = entry.get("method", "cached_screen")
        # Streamed Logan scans also carry abundance and the identity of the object read.
        extra = {k: entry[k] for k in ("ref_max_unitig_mean", "alt_max_unitig_mean") if k in entry}
        if "object" in entry:
            extra["kmer_object"] = f"{entry['object']['url']}#etag={entry['object']['etag']}"
    return dict(
        status="kmer_hit" if any(counts) else "kmer_no_hit",
        method=method,
        ref_windows=counts[0],
        alt_windows=counts[1],
        probe_key=probe_key(v, context),
        **extra,
    )
