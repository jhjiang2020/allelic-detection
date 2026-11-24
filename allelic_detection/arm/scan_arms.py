"""Estimate unphased allele dosage by arm using equal gene weights and a depth-aware model."""

import argparse
import csv
import gzip
import math
import random
import statistics
from collections import Counter, defaultdict
from functools import lru_cache

from ..report import arm_summary
from .result_files import directory_output


def load(path):
    with gzip.open(path, "rt") if str(path).endswith(".gz") else open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


@lru_cache(maxsize=100000)
def logprob(k, n, p, rho):
    # Equally likely REF-high and ALT-high states; add uniform outliers for gene-specific ASE.
    strength = 1 / rho - 1
    a, b = p * strength, (1 - p) * strength
    norm = (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + math.lgamma(strength)
        - math.lgamma(n + strength)
        - math.lgamma(a)
        - math.lgamma(b)
    )
    x = math.exp(norm + math.lgamma(k + a) + math.lgamma(n - k + b))
    y = math.exp(norm + math.lgamma(k + b) + math.lgamma(n - k + a))
    return math.log(0.92 * (x + y) / 2 + 0.08 / (n + 1))


def percentiles(values):
    values.sort()
    return values[int(0.025 * len(values))], values[
        min(len(values) - 1, int(0.975 * len(values)))
    ]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("counts", "arms", "out"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--mode", choices=["rna-split", "dna", "proxy-dna"], required=True)
    p.add_argument(
        "--baseline",
        nargs="+",
        required=True,
        help="putative balanced, covered autosomal chromosome(s)",
    )
    p.add_argument("--min-depth", type=int, default=12)
    p.add_argument("--min-genes", type=int, default=12)
    p.add_argument("--block-mb", type=float, default=5)
    p.add_argument("--resamples", type=int, default=500)
    a = p.parse_args(argv)
    if min(a.min_depth, a.min_genes, a.resamples) < 1 or a.block_mb <= 0:
        p.error("positive depth, genes, block size and bootstrap count needed")
    blocksize = max(1, int(a.block_mb * 1e6))
    arms = load(a.arms)
    bounds = {(r["chrom"], r["arm"]): (int(r["start0"]), int(r["end0"])) for r in arms}
    if not set(a.baseline) <= set(c for c, s in bounds) or any(
        not c.removeprefix("chr").isdigit() for c in a.baseline
    ):
        p.error("baseline must use autosomes present in arms.tsv")
    candidates = defaultdict(list)
    nsites = Counter()
    nrows = Counter()
    ascertained = Counter()
    seen = set()
    for row in load(a.counts):
        key = row["chrom"], row["arm"]
        pos = int(row["pos"])
        if (
            key not in bounds
            or not bounds[key][0] <= pos - 1 < bounds[key][1]
            or (key[0], pos) in seen
        ):
            raise ValueError("count rows and arm inventory disagree")
        seen.add((key[0], pos))
        nrows[key] += 1
        if row["saturated"] == "1":
            continue
        if a.mode == "rna-split":
            dr, da, other = (
                int(row[k]) for k in ("discover_ref", "discover_alt", "discover_other")
            )
            if (
                min(dr, da) < 3
                or min(dr, da) / (dr + da) < 0.10
                or other / (dr + da + other) > 0.05
            ):
                continue
            ref, alt, other = (
                int(row[k]) for k in ("test_ref", "test_alt", "test_other")
            )
        else:
            if row["dna_het"] == ".":
                p.error(
                    "DNA mode requires a panel annotated with independent variant calls"
                )
            if row["dna_het"] != "1":
                continue
            ref, alt, other = (int(row[k]) for k in ("ref_n", "alt_n", "other_n"))
        ascertained[key] += 1
        depth = ref + alt
        if depth < a.min_depth or other / (depth + other) > 0.05:
            continue
        nsites[key] += 1
        candidates[key, row["gene"]].append((depth, -pos, alt, row))
    by_arm = defaultdict(list)
    selected = []
    for (key, gene), sites in sorted(candidates.items()):
        n, neg_pos, k, row = max(sites, key=lambda s: s[:2])
        block = (-neg_pos - 1) // blocksize
        by_arm[key].append((k, n, -neg_pos, block))
        selected.append(
            dict(
                chrom=key[0],
                arm=key[1],
                gene=gene,
                pos=-neg_pos,
                ref=row["ref"],
                alt=row["alt"],
                ref_n=n - k,
                alt_n=k,
                depth=n,
                alt_fraction=k / n,
                minor_fraction=min(k, n - k) / n,
                block=block,
                genotype_evidence=a.mode,
            )
        )
    control = [
        (k, n)
        for (c, arm), values in by_arm.items()
        if c in a.baseline
        for k, n, _, _ in values
    ]

    def breadth(key):
        lo, hi = bounds[key]
        values = by_arm[key]
        return (
            len({block for k, n, pos, block in values}),
            len({int(4 * (pos - 1 - lo) / (hi - lo)) for k, n, pos, block in values}),
        )

    def adequate(key):
        blocks, quarters = breadth(key)
        return len(by_arm[key]) >= a.min_genes and blocks >= 3 and quarters >= 3

    control_ok = len(control) >= 2 * a.min_genes and all(
        adequate(key) for key in bounds if key[0] in a.baseline
    )
    rho = None
    if control_ok:
        grid = [0.001, 0.003, 0.006, 0.01, 0.02, 0.035, 0.05, 0.075, 0.10, 0.15, 0.20]
        rho = max(
            grid,
            key=lambda r: sum(logprob(min(k, n - k), n, 0.5, r) for k, n in control),
        )
    rng = random.Random(210522)
    output = []
    calls = {}
    for arm in arms:
        key = (arm["chrom"], arm["arm"])
        values = by_arm[key]
        if nrows[key] != int(arm["panel_sites"]):
            raise ValueError(f"count file is incomplete on {key}")
        blocks, quarters = breadth(key)
        fractions = [min(k, n - k) / n for k, n, _, _ in values]
        row = dict(
            chrom=key[0],
            arm=key[1],
            evidence=a.mode,
            panel_sites=nrows[key],
            ascertained=ascertained[key],
            depth_pass_sites=nsites[key],
            genes=len(values),
            blocks=blocks,
            quarters=quarters,
            median_depth=statistics.median(n for k, n, pos, block in values)
            if values
            else ".",
            median_folded=round(statistics.median(fractions), 4) if values else ".",
            model_minor=".",
            rho=rho if rho is not None else ".",
            delta_logL=".",
            delta_lo=".",
            delta_hi=".",
        )
        if not adequate(key):
            status = "insufficient_coverage"
        elif not control_ok:
            status = "insufficient_baseline"
        elif not key[0].removeprefix("chr").isdigit():
            status = "sex_chromosome_review"
        else:
            grid = sorted({i / 100 for i in range(5, 51)} | {1 / 3})
            profile = [
                sum(logprob(min(k, n - k), n, p, rho) for k, n, _, _ in values)
                for p in grid
            ]
            fitted = grid[max(range(len(grid)), key=profile.__getitem__)]
            groups = defaultdict(list)
            for k, n, pos, block in values:
                k = min(k, n - k)
                groups[block].append(
                    logprob(k, n, 1 / 3, rho) - logprob(k, n, 0.5, rho)
                )
            stats = [(sum(v), len(v)) for v in groups.values()]
            delta = sum(s for s, n in stats) / len(values)
            boots = []
            for i in range(a.resamples):
                draw = rng.choices(stats, k=len(stats))
                boots.append(sum(s for s, n in draw) / sum(n for s, n in draw))
            lo, hi = percentiles(boots)
            row.update(
                model_minor=round(fitted, 4),
                delta_logL=round(delta, 4),
                delta_lo=round(lo, 4),
                delta_hi=round(hi, 4),
            )
            if key[0] in a.baseline:
                status = "calibration_arm"
            elif lo > 0 and 0.25 <= fitted <= 0.40:
                status = "two_to_one_like"
            elif lo > 0:
                status = "other_imbalance"
            elif hi < 0:
                status = "balanced_model_favored"
            else:
                status = "unresolved"
        calls[key] = status
        output.append(dict(**row, status=status))
    chroms = []
    for chrom in dict.fromkeys(r["chrom"] for r in arms):
        p_arm, q_arm = (calls.get((chrom, side), "unassayed") for side in ("p", "q"))
        if p_arm == q_arm == "two_to_one_like":
            status = "both_arms_two_to_one_like"
        elif chrom in a.baseline:
            status = "calibration_chromosome" if control_ok else "insufficient_baseline"
        elif "two_to_one_like" in (p_arm, q_arm):
            status = "one_arm_two_to_one_like"
        elif p_arm == q_arm == "balanced_model_favored":
            status = "balanced_model_favored_on_both_arms"
        else:
            status = "unresolved"
        chroms.append(
            dict(chrom=chrom, p_status=p_arm, q_status=q_arm, chromosome_screen=status)
        )
    with directory_output(a.out) as out:
        write(out / "arms.tsv", output)
        write(out / "chromosomes.tsv", chroms)
        if selected:
            write(out / "genes.tsv", selected)
        else:
            (out / "genes.tsv").write_text(
                "chrom\tarm\tgene\tpos\tref\talt\tref_n\talt_n\tdepth\talt_fraction\tminor_fraction\tblock\tgenotype_evidence\n"
            )

        arm_summary(out, output, a.mode, a.baseline)


if __name__ == "__main__":
    main()
