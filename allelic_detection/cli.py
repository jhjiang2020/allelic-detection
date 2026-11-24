"""Command line for discovery, access planning, allele counts and reports."""

import argparse
import json
import sys
from pathlib import Path

from . import acquisition, discovery, hosted, workflow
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
    except (OSError, ValueError, KeyError, EOFError) as exc:
        p.exit(2, f"allelic: {exc}\n")


if __name__ == "__main__":
    main()
