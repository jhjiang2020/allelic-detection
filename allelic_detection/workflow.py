"""Select the access path before any raw read can be opened."""

import struct
from pathlib import Path

from .acquisition import make_plan
from .arm.result_files import directory_output
from .common import asset, manifest, target
from .counting import regional_count
from .hosted import export_queries
from .kmer import evidence
from .regional import RangeSource
from .report import summarize


def scan(path, out, budget=32 << 20, scanner=None):
    if Path(out).exists():
        raise FileExistsError(out)
    m, base = manifest(path)
    if budget < 1:
        raise ValueError("expected positive regional byte budget")
    if m["mode"] == "focal":
        length, context = target(m, base)
    elif not m.get("chromosomes") or not m.get("assembly"):
        raise ValueError("specify chromosomes and assembly for arm mode")
    rows = []
    selected = []
    for lib in m["libraries"]:
        row = {
            k: lib[k]
            for k in (
                "run",
                "assay",
                "sample",
                "accession",
                "gsm",
                "title",
                "donor",
                "condition",
                "replicate",
                "target",
                "role",
                "genotype",
            )
            if k in lib
        }
        row["transferred_bytes"] = 0
        aligned = lib.get("alignment")
        if m["mode"] == "arms":
            if (
                aligned
                and aligned.get("assembly") == m["assembly"]
                and "://" not in aligned["path"]
                and aligned.get("index")
                and asset(base, aligned["path"]).is_file()
                and asset(base, aligned["index"]).is_file()
            ):
                row["status"] = "local_arm_input"
            elif lib.get("raw"):
                row["status"] = "arm_raw_candidate"
                selected.append(lib)
            else:
                row["status"] = "arm_input_unavailable"
        else:
            row.update(
                {k: m["variant"][k] for k in ("assembly", "chrom", "pos", "ref", "alt")}
            )
            if aligned:
                source = RangeSource(budget)
                try:
                    row.update(regional_count(lib, m, base, length, source))
                except (OSError, ValueError, KeyError, struct.error, EOFError) as exc:
                    row["reason"] = f"regional access: {exc}"
                finally:
                    row["transferred_bytes"] = source.transferred
            if row.get("status") != "counted":
                if lib.get("raw"):
                    try:
                        row.update(
                            evidence(
                                lib,
                                base,
                                m["variant"],
                                context,
                                m.get("hosted_hits"),
                                scanner,
                            )
                        )
                    except (OSError, KeyError, ValueError) as exc:
                        row.update(
                            status="kmer_unavailable",
                            reason=f"{row.get('reason', '')} {exc}".strip(),
                        )
                    if row["status"] == "kmer_hit":
                        selected.append(lib)
                else:
                    row["status"] = "regional_input_unavailable"
        rows.append(row)
    plan = make_plan(m, base, selected)
    with directory_output(out) as output:
        if m["mode"] == "focal" and any(
            r["status"] == "kmer_unavailable" for r in rows
        ):
            try:
                export_queries(path, output / "queries")
            except ValueError as exc:
                (output / "probe-status.txt").write_text(str(exc) + "\n")
        summarize(output, rows, plan)
    return rows, plan
