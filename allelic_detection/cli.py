"""Command line for discovery, access planning, allele counts and reports."""

import argparse
import json
import sys
from pathlib import Path

from . import acquisition, discovery, hosted, logan, workflow
from .arm import build_panel, count_sites, scan_arms, select_panel
from .common import read_json


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    arm = {
        "arm-panel": select_panel,
        "arm-count": count_sites,
        "arm-report": scan_arms,
        "arm-build-panel": build_panel,
    }
    if argv and argv[0] in arm:
        return arm[argv[0]].main(argv[1:])
    p = argparse.ArgumentParser(prog="allelic")
    sub = p.add_subparsers(dest="action", required=True)
    for name in arm:
        sub.add_parser(name, help=arm[name].__doc__.splitlines()[0])
    d = sub.add_parser(
        "discover", help="join GEO and ENA metadata into a scan manifest"
    )
    d.add_argument("accession")
    d.add_argument("--assay", choices=["ATAC", "RNA", "ChIP"], required=True)
    d.add_argument(
        "--template",
        required=True,
        help="query JSON, with reference paths relative to the output manifest",
    )
    d.add_argument("--soft", help="cached GEO SOFT gzip")
    d.add_argument("--ena", help="cached ENA filereport TSV")
    d.add_argument("--out", required=True)
    s = sub.add_parser(
        "scan", help="count a variant, or plan inputs for an RNA arm screen"
    )
    s.add_argument("manifest")
    s.add_argument("--out", required=True)
    s.add_argument(
        "--unitig-scanner",
        help="trusted compiled scan_unitigs executable for local FASTAs",
    )
    s.add_argument(
        "--max-region-bytes",
        type=int,
        default=32 << 20,
        help="per-library HTTPS budget including BAI",
    )
    for action in ("probes", "import-hosted"):
        k = sub.add_parser(
            action,
            help="prepare focal probes or import two matching sequence-index exports",
        )
        k.add_argument("manifest")
        k.add_argument("--out", required=True)
        if action == "import-hosted":
            for name in ("query", "ref", "alt"):
                k.add_argument("--" + name, required=True)
    for action in ("approve", "align"):
        a = sub.add_parser(
            action,
            help="review raw plan and issue a receipt"
            if action == "approve"
            else "execute an approved raw plan",
        )
        for name in ("plan", "adapter", "config", "receipt"):
            a.add_argument("--" + name, required=True)
        if action == "align":
            a.add_argument("--out", required=True)
    lp = sub.add_parser("logan-plan", help="check Logan unitig objects for a focal manifest (no download)")
    lp.add_argument("manifest", nargs="+",
                    help="focal manifest; several give one multi-site plan that streams each run once")
    lp.add_argument("--out", required=True)
    pick = lp.add_mutually_exclusive_group()
    pick.add_argument("--runs", help="file with one run accession per line")
    pick.add_argument("--from-ledger", help="hosted ledger; plan runs lacking a completed lookup")
    lp.add_argument("--release-hint", default="v1.2")
    la = sub.add_parser("approve-logan", help="review a Logan plan above budget and issue a receipt")
    la.add_argument("--plan", required=True)
    la.add_argument("--receipt", required=True)
    ls = sub.add_parser("logan-scan", help="stream planned Logan objects through the exact 31-mer scanner")
    ls.add_argument("--plan", required=True)
    ls.add_argument("--out", required=True, help="scan directory; completed runs are skipped")
    ls.add_argument("--unit", type=int, action="append", help="1-based plan run (repeatable); default all")
    ls.add_argument("--scanner", help="compiled scan_unitigs; default builds it with $CXX")
    ls.add_argument("--workers", type=int, default=1)
    ls.add_argument("--budget-bytes", type=int, default=logan.DEFAULT_BUDGET)
    ls.add_argument("--receipt")
    ls.add_argument("--zstd", default="zstd")
    lc = sub.add_parser("logan-collect", help="rank completed Logan scans and write hits JSON")
    lc.add_argument("--plan", required=True)
    lc.add_argument("--scan", required=True)
    lc.add_argument("--out", required=True)
    lc.add_argument("--hits-dir")
    hq = sub.add_parser("hosted-queue", help="paced Logan-Search submission sheet for an operator")
    hq.add_argument("manifest")
    hq.add_argument("--out", required=True)
    hq.add_argument("--ledger")
    hq.add_argument("--plan", help="Logan plan, to order runs by object size")
    hq.add_argument("--min-gap-seconds", type=int, default=hosted.PACING["min_gap_seconds"])
    hl = sub.add_parser("hosted-ledger", help="record one hosted per-run unitig lookup")
    hl.add_argument("manifest")
    hl.add_argument("--ledger", required=True)
    hl.add_argument("--run", required=True)
    hl.add_argument("--allele", choices=["ref", "alt"], required=True)
    hl.add_argument("--status", choices=sorted(hosted.STATUSES))
    hl.add_argument("--export", help="FASTA of unitigs the service returned")
    hl.add_argument("--note", default="")
    a = p.parse_args(argv)
    try:
        if a.action == "discover":
            m = discovery.discover(
                a.accession, a.assay, read_json(a.template), a.ena, a.soft
            )
            with Path(a.out).open("x") as f:
                json.dump(m, f, indent=2)
        elif a.action == "scan":
            rows, plan = workflow.scan(
                a.manifest, a.out, a.max_region_bytes, a.unitig_scanner
            )
            print(
                f"{len(rows)} library results; {len(plan['runs'])} raw candidates; "
                f"{plan['known_bytes']:,} known transfer bytes; {plan['unknown_files']} unknown file sizes."
            )
        elif a.action == "probes":
            hosted.export_queries(a.manifest, a.out)
        elif a.action == "import-hosted":
            hosted.import_exports(a.manifest, a.query, a.ref, a.alt, a.out)
        elif a.action == "approve":
            acquisition.approve(a.plan, a.adapter, a.config, a.receipt)
        elif a.action == "align":
            acquisition.align(a.plan, a.adapter, a.config, a.receipt, a.out)
        elif a.action == "logan-plan":
            queries = [hosted.focal_query(path) for path in a.manifest]
            if a.runs:
                runs = [x.strip() for x in Path(a.runs).read_text().split() if x.strip()]
            elif a.from_ledger:
                if len(a.manifest) > 1:
                    raise ValueError("--from-ledger takes one manifest; pass --runs for a multi-site plan")
                runs = hosted.unresolved_runs(a.manifest[0], a.from_ledger)
            else:
                runs = [lib["run"] for m, _ in queries for lib in m["libraries"]]
            if len(queries) == 1:
                m, context = queries[0]
                plan = logan.make_plan(m["variant"], context, runs, a.release_hint)
            else:
                plan = logan.make_multisite_plan([(m["variant"], c) for m, c in queries], runs, a.release_hint)
                print("sites: " + ", ".join(s["id"] for s in plan["sites"]))
            with Path(a.out).open("x") as f:
                json.dump(plan, f, indent=2)
            print(f"{len(plan['runs'])} runs; {plan['total_bytes']:,} compressed bytes; "
                  f"{plan['missing']} without an object; {plan['errors']} errors; plan {plan['plan_id'][:16]}")
        elif a.action == "approve-logan":
            logan.approve(a.plan, a.receipt)
        elif a.action == "logan-scan":
            results = logan.scan(a.plan, a.out, a.unit, a.scanner, a.workers, a.budget_bytes,
                                 a.receipt, zstd=a.zstd)
            for r in results:
                print("\t".join(str(r.get(k, "")) for k in ("run", "status", "bytes", "seconds", "reason")))
            if any(r["status"] == "failed" for r in results):
                return 1
        elif a.action == "logan-collect":
            rows = logan.collect(a.plan, a.scan, a.out, a.hits_dir)
            done = [r for r in rows if r["scan_status"] == "complete"]
            calls = {}
            for r in done:
                calls[r["allele_call"]] = calls.get(r["allele_call"], 0) + 1
            print(f"{len(done)}/{len(rows)} runs complete; calls {calls}")
        elif a.action == "hosted-queue":
            rows, local = hosted.make_queue(a.manifest, a.out, a.ledger, a.plan,
                                            pacing={"min_gap_seconds": a.min_gap_seconds})
            print(f"{len(rows)} lookups queued; {len(local)} runs outside the hosted index")
        elif a.action == "hosted-ledger":
            row = hosted.record_lookup(a.manifest, a.ledger, a.run, a.allele, a.status, a.export, a.note)
            print(f"{row['run']} {row['allele']} {row['status']} windows={row['windows']}")
    except (OSError, ValueError, KeyError, EOFError) as exc:
        p.exit(2, f"allelic: {exc}\n")


if __name__ == "__main__":
    sys.exit(main())
