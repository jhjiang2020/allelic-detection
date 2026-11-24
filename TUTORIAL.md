# Count alleles in public sequencing data

Use this tool to count the two alleles at one variant in ATAC-seq, RNA-seq or ChIP-seq. You can also use RNA-seq to check for a shift in allele dosage across chromosome arms.

**Each query needs a JSON manifest.** This file tells `allelic scan` what to measure and which libraries to use. An agent can create it from your prompt, or you can create it yourself. Both workflows use GSE188422, a coronary ATAC-seq study, to find donors who may be heterozygous at rs62362364.

## Run with an agent

Open the repository in your agent and give it this prompt. The skill instructions are in [public-allelic-detection](skills/public-allelic-detection/SKILL.md).

> Use the public-allelic-detection skill in this repository. Find candidate heterozygous donors at rs62362364 in GSE188422. Use the cached study metadata, verified hg38 reference window and k-mer results in `examples/cached/`. Create `results/rs62362364/query.json` for all 35 ATAC runs. Query a matching indexed alignment first if one is available. For raw-only runs, use the cached k-mer results. Report which runs have evidence for both alleles, one allele, no hit or no available screen. Show me the query file, the evidence table, the proposed runs and the total FASTQ transfer. Stop before downloading or aligning raw reads. Wait for my approval.

The agent writes the target in `template.json`. It runs `allelic discover` to build `query.json`, checks the runs, then passes that file to `allelic scan`. The scan writes a separate `raw-plan.json` with the proposed transfer.

For a chromosome-arm query, use this prompt instead.

> Use the public-allelic-detection skill to check chromosomes 8 and 20 in RNA run SRR20824723 from GSE210522. Use chromosome 2 as the baseline. Create `results/rna-arms/query.json`. Use the cached site counts and the split-RNA method. Skip the k-mer screen. Show me the query file and the arm results. Use only the files in this repository.

For a new study, change the accession, assay and biological question. For a focal query, specify the variant, the genome assembly and the donor group you want to study. For an arm query, specify the RNA libraries, target chromosomes and baseline. Tell the agent which local files it may use.

## Run it yourself

Run the commands from the repository root. Use Python 3.10 or later. After setup, the examples run offline. Use a fresh output folder for each query or rerun.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install .
```

### 1. Write the focal query template

Create a working folder. Copy the checked reference window and the three available k-mer results. Save the JSON below as the discovery template.

```sh
query_dir=results/rs62362364
mkdir -p "$query_dir"
cp examples/cached/atac.window.json examples/cached/*.hits.json "$query_dir/"
cat > "$query_dir/template.json" <<'JSON'
{
  "schema": 1,
  "mode": "focal",
  "variant": {"id": "rs62362364", "assembly": "hg38", "chrom": "chr5", "pos": 56145744, "ref": "G", "alt": "C"},
  "reference": {"assembly": "hg38", "window": "atac.window.json"},
  "run_settings": {
    "SRR16865983": {"kmer": {"hits": "SRR16865983.hits.json"}},
    "SRR16865984": {"kmer": {"hits": "SRR16865984.hits.json"}},
    "SRR16866009": {"kmer": {"hits": "SRR16866009.hits.json"}}
  }
}
JSON
```

`variant.pos` is the 1-based position. `ref` and `alt` are the reference and alternate alleles on that assembly. For a new variant, obtain these values from a verified variant record. Set `reference.fasta` to the matching indexed FASTA, or supply a verified `reference.window` that covers the new site. Local paths are relative to the **finished manifest**. The optional `run_settings` section attaches cached evidence to specific runs. For a new query, omit these entries unless you have evidence for the same variant and run.

### 2. Generate and review the query JSON

```sh
allelic discover GSE188422 --assay ATAC --template "$query_dir/template.json" \
  --soft examples/cached/GSE188422.soft.gz --ena examples/cached/PRJNA778764.ena.tsv \
  --out "$query_dir/query.json"
```

Open `results/rs62362364/query.json`. Discovery keeps the target and reference, then adds a `libraries` list with 35 runs. Check the sample identity. Each library needs a unique `run`, an `assay` and a `layout` such as `paired`. The `raw` list gives the FASTQ URLs, compressed sizes in bytes and MD5 checksums. For a new study, omit `--soft` and `--ena` to fetch live metadata.

If you already know the libraries, you can write the finished manifest directly. For an indexed library, set `alignment.assembly`, `alignment.path` and `alignment.index`. Include the called-cell `barcodes` file when counting a cell-selected sample. The macrophage example shows a complete manifest for two libraries. [Indexed ATAC manifest](examples/cached/atac.json)

### 3. Run the focal scan and read the evidence

```sh
allelic scan "$query_dir/query.json" --out "$query_dir/scan"
```

**Use regional access first.** The tool reads the variant interval when it has a matching indexed alignment. Remote BAM access requires a BAI and a server that supports byte ranges. In a separate macrophage ATAC example, the archive supplied BAMs and the earlier analysis built local indexes. Replaying the query for SRR28754674 used 4.31 MB, including index data, for a 4.03 GB BAM. [Regional access validation](VALIDATION.md#regional-access-and-storage)

**Use the optional k-mer prescan for raw-only runs.** It checks short sequences that cross the variant. This lets you prioritize donors in a large cohort before transferring FASTQs. Open `scan/evidence.tsv` in the query folder.

| Cached result in GSE188422 | What to do |
|---|---|
| SRR16865983 has REF and ALT hits | Prioritize this sample for heterozygote follow-up. |
| SRR16865984 has REF hits only | Keep it on the shortlist. Low coverage can hide the other allele. |
| SRR16866009 has no hit | Record the negative screen. The genotype is unresolved. |
| The other 32 runs have no screen in this example | Record missing evidence. Their genotypes are unresolved. |

For runs with missing evidence, the `scan/queries/` folder contains the two allele sequences for an optional index search. Use matched donor DNA if you need a confirmed genotype. Use aligned fragments to measure allele imbalance. Open `scan/raw-plan.json` for the proposed transfer. The two shortlisted runs require **27.31 GB** of compressed FASTQs. Review the runs, bytes and alignment settings before you authorize any raw download or alignment. Only the user gives approval. [Raw alignment commands](README.md#approve-a-raw-alignment)

You can also skip the prescan and analyze every donor. The cached ENA metadata list **515.83 GB** for all 35 runs. Approve the full transfer, use your own pipeline to align all runs to hg38, then put each BAM and index in the query manifest and run the focal scan. The built-in focal raw plan includes runs with k-mer hits.

### 4. Run an RNA chromosome-arm query

For an arm query, set `mode` to `arms`. Set the top-level `assembly`, `chromosomes` and `libraries`. Include both target and baseline chromosomes. Select RNA libraries from their metadata. A single-variant k-mer screen cannot establish an arm-wide shift, so the arm workflow skips it.

This example already has a complete manifest for SRR20824723. Copy it to make your query file. Open it to see the two FASTQ entries. Pass the baseline to `arm-report`. [RNA arm manifest](examples/cached/rna-arms.json)

```sh
arm_dir=results/rna-arms
mkdir -p "$arm_dir"
cp examples/cached/rna-arms.json "$arm_dir/query.json"
allelic scan "$arm_dir/query.json" --out "$arm_dir/plan"
allelic arm-report --counts examples/cached/rna-counts.tsv.gz \
  --arms examples/cached/arms.tsv --mode rna-split --baseline chr2 \
  --out "$arm_dir/report"
```

The scan estimates **676,963,734 bytes** for possible raw transfer. The report uses cached RNA counts and needs no donor WGS or raw download. Open `report/chromosomes.tsv` in the arm query folder. Both arms of chromosome 20 and the long arm of chromosome 8 show a pattern consistent with a 2:1 allele ratio. The short arm of chromosome 8 is unresolved. For a new alignment, use `arm-panel` and `arm-count` to generate the site counts first. [RNA counting commands](README.md#count-rna-chromosome-arms)

## Check the counter in all three assays

These finished manifests use small indexed slices. Run them directly to see the focal report format.

```sh
mkdir -p results/counts
allelic scan examples/cached/atac.json --out results/counts/atac
allelic scan examples/cached/rna-focal.json --out results/counts/rna
allelic scan examples/cached/chip-rs6518598.json --out results/counts/chip
```

Open each `report.html` for counts and `evidence.json` for quality filters. The donor 7 ATAC libraries give 2 REF / 7 ALT in buffer and 1 REF / 12 ALT after oxLDL. The RNA example gives 5 REF / 12 ALT after the mapping-bias filter. The hg19 H3K27ac ChIP example gives 3 REF / 0 ALT. The Pol II library has overlapping reads, but missing base qualities leave zero usable counts. [Expected results and offline tests](VALIDATION.md)
