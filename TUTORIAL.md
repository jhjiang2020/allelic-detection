# Count alleles in a public library

Run these examples from the repository root. Use Python 3.10 or later. The examples use small files in this repository. After setup, you can run every example offline.

## 1. Set up the tool

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install .
mkdir -p results
```

## 2. Count a variant in three assays

A focal scan asks one question. How many usable fragments cover each allele at one position? REF is the reference allele. ALT is the other allele in the query.

```sh
allelic scan examples/cached/atac.json --out results/atac
allelic scan examples/cached/rna-focal.json --out results/rna
allelic scan examples/cached/chip-rs6518598.json --out results/chip
```

Open `report.html` in each output folder. Read `evidence.json` for the quality filters. These are the expected counts.

| Library | REF | ALT |
|---|---:|---:|
| Macrophage ATAC, donor 7, buffer | 2 | 7 |
| Macrophage ATAC, donor 7, oxLDL | 1 | 12 |
| RNA, SRR20824723, after the mapping-bias filter | 5 | 12 |
| H3K27ac ChIP, rs6518598 | 3 | 0 |
| Pol II ChIP, rs6518598 | 0 | 0 |

The two ATAC rows come from the same donor. In the Pol II library, reads overlapped the site. Missing base qualities prevented a count. In this case, zero usable fragments give no allele fraction.

Each command reads an indexed slice. The ChIP example uses its original hg19 coordinates. A separate replay requested 4.31 MB from a 4.03 GB ATAC BAM and its index. That total includes the index.

## 3. Review raw-only runs

A k-mer is a short sequence. This screen looks for 31-base sequences that cross the variant.

```sh
allelic scan examples/cached/shortlist.json --out results/shortlist
```

Open `results/shortlist/evidence.tsv`. SRR16865983 has hits for both alleles. SRR16865984 has hits for one allele. Both runs enter the list. SRR16866009 has no hit in the cached screen. SRR28353745 has no cached screen. Neither result establishes the donor genotype.

Open `results/shortlist/raw-plan.json`. The two selected runs need **27,314,293,730 bytes** of compressed FASTQ transfer. The scan stops here. For a new variant with missing evidence, look in the output `queries/` folder for the two search files.

## 4. Check the approval step

Run the offline tests.

```sh
python3 -m unittest discover -s tests -q
```

The tests try a missing receipt, a declined request and a changed plan. Each case stops before the program opens a FASTQ. The success test uses a dummy adapter and an empty compressed test file. It checks that an approved job can return an indexed BAM.

For a real job, review the file sizes, runs, adapter and reference configuration. Use `allelic approve` to record your decision. Only then use `allelic align`. The exact commands are in the [raw alignment instructions](README.md#approve-a-raw-alignment).

## 5. Screen RNA chromosome arms

Use the cached counts from SRR20824723. The split-RNA method uses one group of molecules to select sites. It tests the other group. This example uses chromosome 2 as the baseline. It requires no donor WGS.

```sh
allelic scan examples/cached/rna-arms.json --out results/arm-plan
allelic arm-report --counts examples/cached/rna-counts.tsv.gz \
  --arms examples/cached/arms.tsv --mode rna-split --baseline chr2 \
  --out results/arms
```

Open `results/arms/chromosomes.tsv`. Both arms of chromosome 20 show a pattern consistent with a 2:1 allele ratio. Chromosome 8 shows this pattern on the long arm. The short arm is unresolved. RNA alone cannot establish chromosome copy number.

The arm plan lists one run and **676,963,734 bytes** of possible raw transfer. The report uses the cached counts, so it needs no raw transfer. The arm workflow skips k-mer screening.
