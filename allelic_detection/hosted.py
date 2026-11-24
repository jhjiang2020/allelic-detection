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


# --- operator-driven Logan-Search per-run lookups ---------------------------
# Logan-Search documents no programmatic API and no rate limits, so this module
# never contacts it. It plans paced manual submissions, records what came back
# per run and allele, and hands unresolved runs to `allelic logan-plan`.

LEDGER_FIELDS = ["run", "allele", "status", "windows", "max_unitig_mean", "unitigs",
                 "source", "updated_utc", "note"]
STATUSES = {"pending", "returned", "blast_failed_rows_present", "timeout", "unavailable",
            "outside_hosted_index"}
TERMINAL = {"returned", "blast_failed_rows_present"}
PACING = dict(max_in_flight=1, min_gap_seconds=60, pause_after_consecutive_failures=3, pause_seconds=900)


def read_ledger(path):
    if not Path(path).exists():
        return {}
    with Path(path).open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        if rows.fieldnames != LEDGER_FIELDS:
            raise ValueError("unexpected ledger columns")
        return {(r["run"], r["allele"]): r for r in rows}


def _write_ledger(path, ledger):
    path = Path(path)
    tmp = path.with_name(path.name + ".part")
    with tmp.open("w") as f:
        w = csv.DictWriter(f, LEDGER_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(sorted(ledger.values(), key=lambda r: (r["run"], r["allele"])))
    tmp.replace(path)


def after_hosted_cutoff(lib):
    from .logan import HOSTED_INDEX_CUTOFF

    first = lib.get("first_public") or ""
    return bool(first) and first[:10] > HOSTED_INDEX_CUTOFF


def record_lookup(path, ledger_path, run, allele, status=None, export=None, note=""):
    """Record one hosted per-run unitig lookup. A completed allele is never overwritten."""
    from .logan import match_fasta, now, parse_rows

    m, context = focal_query(path)
    if run not in {lib["run"] for lib in m["libraries"]}:
        raise ValueError(f"{run} is not in this manifest")
    if allele not in ("ref", "alt"):
        raise ValueError("allele must be ref or alt")
    status = status or ("returned" if export else None)
    if status not in STATUSES:
        raise ValueError(f"status must be one of {sorted(STATUSES)}")
    if export and status not in TERMINAL:
        raise ValueError("an export implies status returned or blast_failed_rows_present")
    ledger = read_ledger(ledger_path)
    old = ledger.get((run, allele))
    if old and old["status"] in TERMINAL:
        raise ValueError(f"{run} {allele} already recorded as {old['status']}")
    row = dict(run=run, allele=allele, status=status, windows="", max_unitig_mean="", unitigs="",
               source="", updated_utc=now(), note=note)
    if export:
        # Re-derive the evidence from the returned sequences; never trust a service summary.
        h = parse_rows(match_fasta(export, context, m["variant"]["alt"]), run)
        best = h[f"{allele}_max"]
        row.update(windows=len(h[f"{allele}_offsets"]), max_unitig_mean="" if best is None else best,
                   unitigs="|".join(h[f"{allele}_unitigs"]), source=str(export))
    ledger[(run, allele)] = row
    _write_ledger(ledger_path, ledger)
    return row


def unresolved_runs(path, ledger_path):
    """Runs without a completed hosted lookup for both alleles, in manifest order."""
    m, _ = focal_query(path)
    ledger = read_ledger(ledger_path)
    return [
        lib["run"]
        for lib in m["libraries"]
        if any(ledger.get((lib["run"], a), {}).get("status") not in TERMINAL for a in ("ref", "alt"))
    ]


def make_queue(path, out, ledger_path=None, plan_path=None, batch=10, pacing=None):
    """Paced submission sheet for the operator; small objects first when sizes are known."""
    pacing = {**PACING, **(pacing or {})}
    m, _ = focal_query(path)
    ledger = read_ledger(ledger_path) if ledger_path else {}
    sizes = {}
    if plan_path:
        sizes = {e["run"]: e.get("bytes") for e in read_json(plan_path)["runs"]}
    rows, local = [], []
    for lib in m["libraries"]:
        if after_hosted_cutoff(lib):
            local.append(lib["run"])
            continue
        for allele in ("ref", "alt"):
            if ledger.get((lib["run"], allele), {}).get("status") in TERMINAL:
                continue
            rows.append(dict(run=lib["run"], allele=allele, bytes=sizes.get(lib["run"])))
    rows.sort(key=lambda r: (r["bytes"] is None, r["bytes"] or 0, r["run"], r["allele"]))
    with Path(out).open("x") as f:
        for k, v in pacing.items():
            f.write(f"# {k}={v}\n")
        f.write("# Logan-Search publishes no rate limits; keep one job in flight and stop on repeated failures.\n")
        if local:
            f.write(f"# outside_hosted_index (first public after the v1 cutoff; use logan-plan): {','.join(local)}\n")
        w = csv.DictWriter(f, ["order", "batch", "run", "allele", "probe", "bytes"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for i, r in enumerate(rows):
            w.writerow(dict(order=i + 1, batch=i // batch + 1, probe=f"{r['allele']}.fa", **r))
    return rows, local
