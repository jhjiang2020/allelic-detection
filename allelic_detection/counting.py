"""Count bases in the native assembly using assay-specific molecule rules."""

import tempfile
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pysam

from .arm.count_sites import count_window
from .common import asset
from .fragments import collect_calls, resolve_templates
from .regional import materialize


def regional_count(lib, m, base, length, source):
    v = m["variant"]
    a = lib["alignment"]
    if a["assembly"] != v["assembly"]:
        raise ValueError("alignment assembly differs from variant")
    loc, idx = a["path"], a["index"]
    if not loc or not idx:
        raise ValueError("alignment and index must both be supplied")
    with tempfile.TemporaryDirectory() as tmp:
        fasta = m["reference"].get("fasta")
        options = {"require_index": True}
        if fasta:
            options["reference_filename"] = str(asset(base, fasta))
        if loc.startswith("https://"):
            path = Path(tmp) / "candidate.bam"
            materialize(loc, idx, v["chrom"], v["pos"], path, source)
            transport = "https_bam_bai_range"
        else:
            path = asset(base, loc)
            options["index_filename"] = str(asset(base, idx))
            if not path.is_file() or not asset(base, idx).is_file():
                raise FileNotFoundError("local alignment or index is missing")
            if path.suffix.lower() == ".cram" and not fasta:
                raise ValueError("CRAM requires local indexed reference FASTA")
            transport = "local_index"
        with pysam.AlignmentFile(str(path), **options) as bam:
            if bam.get_reference_length(v["chrom"]) != length:
                raise ValueError("alignment contig length differs from reference")
            counts = at_site(bam, v, lib, base)
    return {
        **counts,
        "transport": transport,
        "status": "counted",
        "assembly": v["assembly"],
        "chrom": v["chrom"],
        "pos": v["pos"],
        "ref": v["ref"],
        "alt": v["alt"],
        "alignment": loc,
        "index": idx,
    }


def at_site(bam, v, lib, base):
    assay = lib["assay"]
    quality = lib.get("baseq", 25 if assay == "RNA" else 30)
    a = SimpleNamespace(
        mapq=lib.get("mapq", 30),
        baseq=quality,
        contig=v["chrom"],
        position=v["pos"],
        layout=lib["layout"],
        barcode_tag="CB" if lib.get("barcodes") else None,
        mapq_255_unique=lib.get("mapq_255_unique", False),
        wasp=lib.get("wasp", False),
        cellranger_mapq=lib.get("cellranger_mapq", False),
        max_units=20000,
    )
    if a.layout not in ("single", "paired") or min(a.mapq, a.baseq) < 0:
        raise ValueError("invalid layout or quality threshold")
    cells = None
    if lib.get("barcodes"):
        cells = set(asset(base, lib["barcodes"]).read_text().splitlines()) - {""}
        if not cells:
            raise ValueError("empty called-cell list")
    if (a.cellranger_mapq or lib.get("cell_resolved")) and not cells:
        raise ValueError("cell-resolved counting requires called-cell barcodes")
    qc = Counter()
    pos0 = v["pos"] - 1
    if assay == "RNA":
        (row,) = count_window(bam, v["chrom"], [pos0], [v], a, cells)
        qc.update(
            {
                "conflict": row["conflict_n"],
                "saturated": row["saturated"],
                "overlapping_records": bam.count(
                    v["chrom"], pos0, pos0 + 1, read_callback="nofilter"
                ),
            }
        )
        r, t, o = (row[k] for k in ("ref_n", "alt_n", "other_n"))
        unit = "cell_umi" if cells else "fragment"
        policy = "cell_umi_agreement" if cells else "duplicate_flags"
    else:
        policy = lib.get("duplicates", "flags")
        if policy not in ("flags", "endpoints"):
            raise ValueError("unknown duplicate policy")
        calls = collect_calls(bam, a, cells, qc)
        usable = list(resolve_templates(calls, policy == "endpoints", qc))
        tally = Counter(c.base for c in usable)
        r, t = tally[v["ref"]], tally[v["alt"]]
        o = sum(tally.values()) - r - t
        unit = "fragment"
        qc["ref_internal_5bp"] = sum(
            c.base == v["ref"] and c.end_distance >= 5 for c in usable
        )
        qc["alt_internal_5bp"] = sum(
            c.base == v["alt"] and c.end_distance >= 5 for c in usable
        )
        qc["ref_reverse"] = sum(c.base == v["ref"] and c.reverse for c in usable)
        qc["alt_reverse"] = sum(c.base == v["alt"] and c.reverse for c in usable)
    return dict(
        ref_n=r,
        alt_n=t,
        other_n=o,
        unit=unit,
        qc=dict(qc),
        mapq=a.mapq,
        baseq=a.baseq,
        duplicate_policy=policy,
        wasp=a.wasp if assay == "RNA" else False,
        depth=r + t,
        alt_fraction=t / (r + t) if r + t else None,
    )
