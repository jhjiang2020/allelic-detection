# Count alleles in a public library

The tool answers two questions. At one variant, how many fragments or molecules support each allele in an ATAC-seq, RNA-seq or ChIP-seq library? Across a chromosome arm, do many expressed variants in an RNA-seq library show a consistent shift in allele dosage?

## Acquisition rules

- **One variant, indexed alignment available.** Read only the region around the variant in the alignment’s native assembly. For macrophage ATAC study PRJNA1102756, the archive supplied BAMs. The earlier analysis built local indexes. With an index, a replay of run SRR28754674 read 4.31 MB including index data for a 4.03 GB BAM. Remote access requires a matching BAI and a server that supports byte ranges.
- **One variant, only raw reads available.** Use the optional k-mer prescan to find candidate donors before transferring FASTQs. The coronary ATAC study GSE188422 has 35 runs. Its cached sequence evidence lets you prioritize donors for a genotype of interest, such as heterozygosity at rs62362364.
- **Chromosome-arm RNA scan.** Select libraries by sample metadata and skip the k-mer shortlist. The GSE210522 example uses RNA run SRR20824723. An arm call needs evidence from many sites across the arm. A hit at one variant cannot select samples for this analysis.

For any raw-read workflow, review the selected runs and total compressed transfer size. Give explicit approval before downloading or aligning reads.

Run the examples from the repository root with Python 3.10 or later. After setup, all examples run offline.

## 1. Set up the tool

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install .
mkdir -p results
```

## 2. Count a variant in three assays

REF is the reference allele. ALT is the other allele in the query.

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

Each command reads a cached, indexed slice. The ChIP example uses its original hg19 coordinates.

## 3. Prescan a multi-donor cohort for one variant

The prescan looks for 31-base sequences that cross the variant and distinguish REF from ALT. It can use a sequence index or cached results without downloading each donor’s reads. This example includes three runs from GSE188422 and one from GSE261697.

```sh
allelic scan examples/cached/shortlist.json --out results/shortlist
```

Open `results/shortlist/evidence.tsv`. If you want heterozygous donors, follow up **SRR16865983** first. Its library has hits for both alleles. **SRR16865984** has hits for REF alone and also enters the shortlist. At low coverage, a heterozygous donor can show only one allele. Use matched donor DNA if you need a confirmed genotype.

SRR16866009 had no hit. SRR28353745 had no cached screen. Both stay outside the example shortlist, and their genotypes remain unresolved.

Open `results/shortlist/raw-plan.json`. The two selected runs need **27,314,293,730 bytes** of compressed FASTQ transfer. This estimate covers the two hits in this example. For a new variant with missing evidence, look in the output `queries/` folder for the two search files.

**To scan the whole cohort**, you can skip the prescan. The 35 runs in GSE188422 total **515.83 GB** of compressed FASTQs in the cached ENA manifest. Review and approve the full transfer first. Use your own alignment workflow to download all runs, align them to hg38 and index each BAM. Supply those alignments to `allelic scan`. The built-in focal raw plan selects only runs with k-mer hits.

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

The arm plan lists one run and **676,963,734 bytes** of possible raw transfer. The report uses the cached counts, so it needs no raw transfer.
