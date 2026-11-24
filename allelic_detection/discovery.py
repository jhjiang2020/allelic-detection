"""Join public GEO SOFT characteristics to ENA runs. Fetches only study metadata."""

import csv
import gzip
import io
import re
import urllib.parse
import urllib.request
from collections import defaultdict

from .ld_proxies import _ssl_context

FIELDS = (
    "run_accession,experiment_accession,sample_accession,library_layout,library_strategy,"
    "read_count,fastq_ftp,fastq_md5,fastq_bytes,study_accession"
)


def samples(lines):
    rows = []
    projects = []
    current = None
    for line in lines:
        key, sep, val = line.rstrip().partition(" = ")
        if not sep:
            continue
        if key == "!Series_relation":
            projects.extend(re.findall(r"\b(?:PRJ(?:NA|EB|DB)|[SED]RP)\d+\b", val))
        if key.startswith("^"):
            current = None
        if key == "^SAMPLE":
            current = defaultdict(list)
            current["gsm"].append(val)
            rows.append(current)
        if current is not None and key.startswith("!Sample_"):
            current[key[8:]].append(val)
    return list(dict.fromkeys(projects)), rows


def metadata(url):
    return urllib.request.urlopen(url, context=_ssl_context(), timeout=60)


def raw_files(row):
    urls = row.get("fastq_ftp", "").split(";") if row.get("fastq_ftp") else []

    def items(key):
        vals = (row.get(key) or "").split(";") if row.get(key) else [None] * len(urls)
        if len(vals) != len(urls):
            raise ValueError(f"{key} has a different file count from fastq_ftp")
        return vals

    return [
        dict(
            url="https://" + url.removeprefix("ftp://").removeprefix("https://"),
            bytes=int(n) if n else None,
            md5=md5,
        )
        for url, n, md5 in zip(urls, items("fastq_bytes"), items("fastq_md5"))
    ]


def discover(accession, assay, template, ena=None, soft=None):
    is_geo = re.fullmatch(r"GSE\d+", accession)
    projects, records = [accession], []
    if is_geo:
        url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{accession[3:][:-3]}nnn/{accession}/soft/{accession}_family.soft.gz"
        with open(soft, "rb") if soft else metadata(url) as stream:
            with gzip.open(stream, "rt") as gz:
                projects, records = samples(gz)
        if not projects and not ena:
            raise ValueError("GEO supplied no archive project; supply an ENA report")
    elif not re.fullmatch(r"(?:[SED]R[PR]\d+|PRJ(?:NA|EB|DB)\d+)", accession):
        raise ValueError("expected GEO series, archive project, study or run accession")
    exps = {}
    for rec in records:
        for exp in re.findall(r"\b[SED]RX\d+\b", " ".join(rec["relation"])):
            exps[exp] = rec
    libraries = {}
    for project in [None] if ena else projects:
        query = urllib.parse.urlencode(
            dict(
                accession=project,
                result="read_run",
                format="tsv",
                limit=0,
                fields=FIELDS + ",submitted_ftp",
            )
        )
        with io.TextIOWrapper(
            open(ena, "rb")
            if ena
            else metadata("https://www.ebi.ac.uk/ena/portal/api/filereport?" + query)
        ) as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                rec = exps.get(row["experiment_accession"])
                if is_geo and rec is None:
                    continue
                if (
                    not is_geo
                    and ena
                    and accession
                    not in (
                        row["run_accession"],
                        row.get("study_accession"),
                        row.get("secondary_study_accession"),
                    )
                ):
                    continue
                if (
                    row["library_strategy"].lower()
                    != {"ATAC": "atac-seq", "RNA": "rna-seq", "ChIP": "chip-seq"}[assay]
                ):
                    continue
                files = raw_files(row)
                submitted = list(
                    filter(None, (row.get("submitted_ftp") or "").split(";"))
                )
                geo_assets = rec["supplementary_file"] if rec is not None else []
                libraries[row["run_accession"]] = dict(
                    run=row["run_accession"],
                    assay=assay,
                    layout=row["library_layout"].lower(),
                    sample=row["sample_accession"],
                    gsm=rec["gsm"][0] if rec else None,
                    title=" | ".join(rec["title"]) if rec else "",
                    source=" | ".join(rec["source_name_ch1"]) if rec else "",
                    characteristics=" | ".join(rec["characteristics_ch1"])
                    if rec
                    else "",
                    accession=accession,
                    raw=files,
                    asset_candidates=list(dict.fromkeys(submitted + geo_assets)),
                )
    if not libraries:
        raise ValueError("no matching runs; verify the assay, accession and metadata")
    # Source files need a reviewed native assembly before they can be used.
    for lib in libraries.values():
        override = template.get("run_settings", {}).get(lib["run"], {})
        lib.update(
            {k: v for k, v in override.items() if k not in ("run", "assay", "raw")}
        )
        names = lib["asset_candidates"]
        pairs = [
            (url, url + ".bai")
            for url in names
            if url.endswith(".bam") and url + ".bai" in names
        ]
        if len(pairs) == 1 and lib.get("alignment_assembly") and "alignment" not in lib:
            bam, bai = pairs[0]

            def https(s):
                return "https://" + s.removeprefix("ftp://").removeprefix("https://")

            lib["alignment"] = dict(
                assembly=lib["alignment_assembly"], path=https(bam), index=https(bai)
            )
    return {**template, "schema": 1, "libraries": list(libraries.values())}
