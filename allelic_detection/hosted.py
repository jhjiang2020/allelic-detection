"""Prepare allele queries and import accession/coverage exports from a sequence index."""

import csv
import json
from pathlib import Path

from .arm.result_files import directory_output
from .common import manifest, read_json, target
from .kmer import canonical, probe_key, probes


def focal_query(path):
    m, base = manifest(path)
    if m["mode"] != "focal":
        raise ValueError("sequence-index searches require a focal variant")
    _, context = target(m, base)
    return m, context


def export_queries(path, out):
    m, context = focal_query(path)
    v = m["variant"]
    groups = probes(v, context)
    seqs = [context, context[:30] + v["alt"] + context[31:]]
    if any(
        {canonical(s[i : i + 31]) for i in range(31)} != set(g)
        for s, g in zip(seqs, groups)
    ):
        raise ValueError("shared allele windows require the local unitig scanner")
    key = probe_key(v, context)
    with directory_output(out) as folder:
        for label, seq in zip(("ref", "alt"), seqs):
            (folder / f"{label}.fa").write_text(f">{label}_{key}\n{seq}\n")
        (folder / "query.json").write_text(
            json.dumps(dict(variant=v, probe_key=key), indent=2)
        )


def coverage(path):
    with Path(path).open(encoding="utf-8-sig") as f:
        line = f.readline()
        f.seek(0)
        rows = csv.DictReader(f, delimiter="\t" if "\t" in line else ",")
        if not {"acc", "kmer_coverage"} <= set(rows.fieldnames or []):
            raise ValueError("expected acc and kmer_coverage columns")
        hits = {}
        for row in rows:
            ratio = float(row["kmer_coverage"])
            if not 0 <= ratio <= 1:
                raise ValueError(
                    "kmer_coverage must be a fraction between zero and one"
                )
            hits[row["acc"]] = max(ratio, hits.get(row["acc"], 0))
        return hits


def import_exports(path, query, ref, alt, out):
    m, context = focal_query(path)
    key = probe_key(m["variant"], context)
    if read_json(query)["probe_key"] != key:
        raise ValueError("exported query does not match this variant and reference")
    tables = [coverage(p) for p in (ref, alt)]
    # Missing from a filtered export does not establish sample membership or a negative.
    observations = {
        lib["run"]: [t.get(lib["run"]) for t in tables] for lib in m["libraries"]
    }
    with Path(out).open("x") as f:
        json.dump(
            dict(probe_key=key, method="hosted_export", coverage=observations),
            f,
            indent=2,
        )
