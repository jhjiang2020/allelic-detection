"""Shared evidence tables and self-contained HTML reports."""

import html
import json

from scipy.stats import binomtest

from .common import tsv


def table(rows, columns):
    headings = "".join(f"<th>{html.escape(label)}</th>" for _, label in columns)

    def line(row):
        cells = []
        for field, _ in columns:
            value = row.get(field)
            cells.append(
                "<td>" + html.escape(str(value) if value is not None else "") + "</td>"
            )
        return "<tr>" + "".join(cells) + "</tr>"

    return (
        "<table><thead><tr>"
        + headings
        + "</tr></thead><tbody>"
        + "".join(map(line, rows))
        + "</tbody></table>"
    )


def page(out, title, paragraphs, rows, columns, links):
    style = (
        "body{font:16px system-ui,sans-serif;margin:2rem;color:#182a37}"
        "table{border-collapse:collapse;font-variant-numeric:tabular-nums}"
        "td,th{text-align:left;padding:.45rem .7rem;border-bottom:1px solid #ccd5da}"
        "th{background:#edf4f5}p{max-width:85ch}nav a{margin-right:1.2em}"
    )
    nav = "".join(f'<a href="{href}">{label}</a>' for href, label in links)
    text = "".join(f"<p>{html.escape(p)}</p>" for p in paragraphs)
    (out / "report.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        f"<title>{title}</title><style>{style}</style><main><h1>{title}</h1>{text}"
        f"{table(rows, columns)}<p><nav>{nav}</nav></main></html>"
    )


def arm_summary(out, rows, mode, baseline):
    columns = [
        ("chrom", "Chromosome"),
        ("arm", "Arm"),
        ("genes", "Genes"),
        ("blocks", "Blocks"),
        ("model_minor", "Fitted minor fraction"),
        ("delta_lo", "Score CI low"),
        ("delta_hi", "Score CI high"),
        ("status", "Arm result"),
    ]
    page(
        out,
        "RNA chromosome-arm screen",
        [
            f"Genotype evidence: {mode}. Calibration: {', '.join(baseline)}.",
            "Each gene contributes one site. The interval describes the difference between the 2:1 and balanced models. "
            "A dosage pattern in RNA alone cannot establish physical chromosome copy number.",
        ],
        rows,
        columns,
        [
            ("arms.tsv", "Arm statistics"),
            ("chromosomes.tsv", "Chromosome calls"),
            ("genes.tsv", "Gene evidence"),
        ],
    )


def summarize(out, rows, plan):
    fields = [
        "run",
        "assay",
        "sample",
        "role",
        "target",
        "status",
        "coverage_status",
        "assembly",
        "chrom",
        "pos",
        "ref",
        "alt",
        "transport",
        "transferred_bytes",
        "unit",
        "ref_n",
        "alt_n",
        "other_n",
        "depth",
        "alt_fraction",
        "fraction_ci_low",
        "fraction_ci_high",
        "genotype",
        "nominal_p",
        "ref_windows",
        "alt_windows",
        "ref_max_unitig_mean",
        "alt_max_unitig_mean",
        "kmer_object",
        "ref_coverage",
        "alt_coverage",
        "reason",
    ]
    for row in rows:
        if row["status"] != "counted":
            continue
        depth = row["depth"]
        if row["qc"].get("saturated"):
            row["coverage_status"] = "unit_limit_exceeded"
        elif not row["qc"].get("overlapping_records"):
            row["coverage_status"] = "no_overlapping_reads"
        elif not depth:
            row["coverage_status"] = "no_usable_ref_or_alt"
        else:
            row["coverage_status"] = "observed"
            test = binomtest(row["alt_n"], depth)
            ci = test.proportion_ci()
            row.update(fraction_ci_low=ci.low, fraction_ci_high=ci.high)
            if row.get("genotype") == "matched_dna_het":
                row["nominal_p"] = test.pvalue
    tsv(out / "evidence.tsv", rows, fields)
    (out / "evidence.json").write_text(json.dumps(rows, indent=2) + "\n")
    (out / "raw-plan.json").write_text(json.dumps(plan, indent=2) + "\n")
    cols = [
        ("run", "Library"),
        ("assay", "Assay"),
        ("sample", "Sample"),
        ("target", "Target"),
        ("role", "Role"),
        ("status", "Access result"),
        ("coverage_status", "Coverage"),
        ("ref_n", "REF"),
        ("alt_n", "ALT"),
        ("ref_windows", "REF windows"),
        ("alt_windows", "ALT windows"),
    ]
    summary = (
        f"Selected {len(plan['runs'])} raw runs. Known compressed transfer: {plan['known_bytes']:,} bytes. "
        f"Files of unknown size: {plan['unknown_files']}."
    )
    if plan["mode"] == "focal":
        v = plan["query"]
        description = (
            f"{v['assembly']} {v['chrom']}:{v['pos']} ({v['ref']} to {v['alt']})."
        )
    else:
        description = "RNA arm inputs for " + ", ".join(plan["query"]) + "."
    page(
        out,
        "Allele evidence",
        [
            description,
            summary,
            "Counts use independent fragments or cell/UMI molecules. Sequence hits select libraries for review. "
            "The confidence interval describes binomial sampling within one library.",
        ],
        rows,
        cols,
        [
            ("evidence.tsv", "Evidence table"),
            ("evidence.json", "Filters and provenance"),
            ("raw-plan.json", "Transfer plan"),
        ],
    )
