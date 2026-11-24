"""Select requested chromosomes/features from the bundled GRCh38 panel and optionally annotate DNA."""

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

from .build_panel import insert_dna
from .result_files import directory_output


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--source",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "assets" / "grch38",
    )
    p.add_argument("--chrom", nargs="+", required=True)
    p.add_argument("--feature", choices=["exon", "utr3"], default="exon")
    p.add_argument("--dna-vcf")
    p.add_argument("--sample")
    p.add_argument("--gq", type=int, default=20)
    p.add_argument("--out", required=True)
    a = p.parse_args(argv)
    if bool(a.dna_vcf) != bool(a.sample):
        p.error("specify both --dna-vcf and --sample")
    with (a.source / "arms.tsv").open() as f:
        arms = [r for r in csv.DictReader(f, delimiter="\t") if r["chrom"] in a.chrom]
    if {r["chrom"] for r in arms} != set(a.chrom):
        p.error("requested contigs are missing from the panel")
    with gzip.open(a.source / "sites.tsv.gz", "rt") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        rows = []
        for r in reader:
            if r["chrom"] in a.chrom and (
                a.feature == "exon" or r["feature"] == "utr3"
            ):
                r["pos"] = int(r["pos"])
                r["dna_het"] = 0 if a.dna_vcf else "."
                rows.append(r)
    if a.dna_vcf:
        insert_dna(rows, a)
    counts = Counter((r["chrom"], r["arm"]) for r in rows)
    for r in arms:
        r["panel_sites"] = counts[r["chrom"], r["arm"]]
    with directory_output(a.out) as out:
        for name, data, columns in [
            ("sites", rows, fields),
            ("arms", arms, list(arms[0])),
        ]:
            with (out / (name + ".tsv")).open("w") as f:
                w = csv.DictWriter(
                    f, fieldnames=columns, delimiter="\t", lineterminator="\n"
                )
                w.writeheader()
                w.writerows(data)


if __name__ == "__main__":
    main()
