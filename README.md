# Allelic detection

Measure human allele evidence at a biallelic SNV in ATAC-seq, RNA-seq or ChIP-seq. Screen RNA for chromosome-arm dosage shifts with the same library metadata and reporting conventions. The package runs locally or on an HPC node.

Start with the [offline tutorial](TUTORIAL.md). It includes real macrophage ATAC, endothelial RNA and GM12878 ChIP examples. See the [validation record](VALIDATION.md) for acquisition costs, source accessions and test scope.

For a variant-focused search, see the [Logan workflow and cost guide](LOGAN_WORKFLOW.md). It covers three modes: operator-driven hosted searches of the Logan v1 index, local streamed scans of Logan v1.2 unitig files (`logan-plan`, `logan-scan`, `logan-collect`), and adapters for [Broad UGER](adapters/uger-logan/README.md) and [AWS Batch](adapters/aws-batch-logan/README.md). It also shows how to estimate transfer, compute and storage before a batch.

## Workflow

| Module | Inputs | Outputs |
|---|---|---|
| Discovery | GEO series, ENA study, BioProject or run accession | JSON manifest with sample/run links, source files, layout, sizes and MD5s |
| Preprocessing and access | Native assembly, reference, alignment and index, or variant-specific sequence evidence | Indexed interval access, shortlist and transfer plan |
| Allele counting | Target and filtered reads | Independent fragment or cell/UMI counts, per-site QC and optional split-molecule counts |
| Statistics and reporting | Counts, genotype evidence, assay metadata and optional arm baseline | TSV, JSON and standalone HTML, with coverage failures retained |

Install with `python3 -m pip install .` in a virtual environment. Run `allelic --help` to list commands. For Codex, the repository contains the [public-allelic-detection skill](skills/public-allelic-detection/SKILL.md). The CLI is also a complete entry point.

## Discover libraries

```sh
allelic discover GSE188422 --assay ATAC --template examples/cached/atac.json \
  --soft examples/cached/GSE188422.soft.gz --ena examples/cached/PRJNA778764.ena.tsv \
  --out examples/cached/discovered-atac.json
```

This cached query resolves 35 runs. Omit the two cache options for live metadata. The template supplies the query and reference. Discovery replaces the library list. Write the new manifest next to its reference files, or use absolute reference paths. Review run membership, donor, assay and technical layout. The assay filter matches the ENA library strategy. Unusual archive labels need manual review. GEO supplementary and ENA submitted files are candidates. Pair each selected alignment with a matching index and verify its assembly. A download URL for FASTQ provides no information about index availability.

## Prepare a focal manifest

Copy a manifest from `examples/cached/`. File paths resolve from the manifest directory. Set `mode` to `focal`. Specify `variant.assembly`, the native `chrom`, 1-based `pos`, `ref` and `alt`. Specify the same assembly plus an indexed local `fasta` under `reference`. Tiny examples use a checked reference `window` with the full contig length. The counter verifies REF and the length of the BAM contig. Use the matching contig name and build. Lift coordinates independently when necessary and verify the resulting REF.

For each library, supply a unique `run`, `assay` and `layout` (`single` or `paired`). Add a native `alignment` with `assembly`, `path` and `index`. Local indexed BAM and CRAM are supported. CRAM needs its local reference FASTA. Remote access supports HTTPS BAM with BAI and a server that honors byte ranges. The default ceiling is 32 MiB per library, including the BAI and compressed blocks. Set `--max-region-bytes` to change it. Missing indexes, ignored ranges and budget exhaustion produce a reason in the report. The remote reader never runs a full-file retrieval fallback. SRA run accessions and unindexed remote BAMs alone cannot be sliced by this reader.

For GEO discovery, optional `run_settings` in the template can attach these fields by accession. A verified `alignment_assembly` enables pairing of a unique listed BAM with its listed `.bam.bai`. Specify `alignment` directly for separately hosted indexes.

- **ATAC and ChIP** honor duplicate flags and collapse overlapping mates. Set `duplicates` to `endpoints` to collapse repeated fragment boundaries. For a cell-selected ATAC library, supply `barcodes`, a file of called CB tags. Keep donor, replicate and condition in the sample metadata. In ChIP, set `target` and `role` (such as IP or input). Report IP and input separately.
- **RNA** counts fragments in bulk. Providing `barcodes` selects cells and uses CB/UB molecules. Set `wasp` to true to require a passing STAR allele-swap tag. Review splicing, expression and mapping bias before interpreting RNA imbalance.
- **Statistics** report the ALT fraction and its exact 95% binomial interval when depth is positive. If independent, matched donor DNA establishes heterozygosity, set `genotype` to `matched_dna_het` to report a nominal two-sided 0.5 test. This per-library sampling model does not account for between-donor variation, ChIP control enrichment or multiple testing. Mapping-bias remapping for ATAC and ChIP is a separate analysis. The shipped focal ATAC result reproduces the archived pre-swap counts.

## Shortlist raw runs at one variant

Supply a `raw` array with one entry per biological FASTQ in read order. Each entry has an HTTPS `url`, compressed `bytes` and `md5`. A verified disk cache can use `local` instead. Look at the units in the report. A k-mer window count measures sequence overlap. Only the aligned counter measures fragments at the genomic position.

A run can supply `kmer.unitigs` for a local FASTA (`.fa`, `.gz` or `.zst`) or `kmer.hits` for a cached run/variant-specific result. Zstandard input needs `zstd` on PATH. For large cached FASTAs compile the original scanner with `c++ -std=c++17 -O3 tools/scan_unitigs.cpp -o scan_unitigs` and pass `--unitig-scanner "$PWD/scan_unitigs"` to `scan`. Check the probes for other genomic matches when evaluating a new locus. Nearby variants, splice junctions and low coverage can reduce sensitivity.

If evidence is missing, the focal scan writes verified REF and ALT query FASTAs. Submit each FASTA separately to a sequence index that includes your runs. Keep the search group, threshold and export for each allele. Import exports with `acc` and fractional `kmer_coverage` columns. Pass the matching REF and ALT files in the correct order. A missing row in a filtered export is unresolved. The project uses one query per submission. [Logan Search documentation](https://docs.logan-search.org/)

```sh
allelic probes query.json --out probes
allelic import-hosted query.json --query probes/query.json --ref ref.csv --alt alt.csv --out hosted.json
```

Set `hosted_hits` in the manifest to `hosted.json`, then rerun `scan` in a fresh output directory. A hit on either allele can select the run. Whole unitig archives and FASTQs are never downloaded by `scan`. A hosted search is submitted by the operator.

To read a run's complete Logan unitig file instead, plan and stream it with `logan-plan` and `logan-scan`, then point `kmer.hits` at the JSON that `logan-collect` writes. These commands store only matching rows. A plan above 50 GB needs an approval receipt. See the [Logan guide](LOGAN_WORKFLOW.md#scan-logan-v12-files-locally).

## Approve a raw alignment

Open `raw-plan.json`. Review the membership, individual file sizes, total transfer and any cached bytes. The estimate covers compressed input payloads. Allow separate disk for staging, reference indexes, sorting and output BAMs. Complete unknown sizes and MD5s and rerun the scan before approval. To approve a subset, select those libraries in the manifest and generate a new plan.

Choose a trusted local adapter. For bulk ATAC or ChIP, the bundled adapter needs BWA and samtools and a JSON configuration with `assembly`, absolute `bwa_index` prefix and optional `threads`. For bulk RNA it needs STAR, samtools and an absolute `star_index` directory. An optional absolute `wasp_vcf` enables STAR swap tags. Check that the index matches the specified assembly. For cell-resolved raw libraries set `cell_resolved` to true and use a chemistry-specific adapter that preserves the required cell and molecule tags.

```sh
allelic approve --plan results/shortlist/raw-plan.json --adapter adapters/bulk-align \
  --config align-config.json --receipt approval.json
allelic align --plan results/shortlist/raw-plan.json --adapter adapters/bulk-align \
  --config align-config.json --receipt approval.json --out results/aligned
```

Only the person approving the job types the displayed confirmation. Plans, adapters and configurations are bound to the receipt by hash. Execution snapshots the approved adapter and config, then checks each job before staging. Each receipt authorizes one transfer attempt. A retry needs fresh approval once staging starts. The tool checks input length and MD5 and publishes the indexed alignments after all jobs succeed. Reuse an output BAM by recording its path, index and native assembly in the manifest. A custom adapter must be a standalone executable or a wrapper for an installed pipeline. It receives `--check JOB.json` for preflight and `JOB.json` for execution. The job includes local FASTQ paths in `reads`, a `config` path, and the required `out_bam` path. The output index must be readable by pysam.

## Count RNA chromosome arms

Use `scan` in `arms` mode to plan access for metadata-selected RNA runs. Specify the panel assembly and chromosomes in the manifest. Then use a suitable local indexed alignment, an indexed reference FASTA, and the public expressed-SNP panel.

```sh
allelic arm-panel --chrom chr2 chr8 chr20 --out results/panel
allelic arm-count --panel results/panel --bam aligned.bam --fasta genome.fa \
  --wasp --out results/counts.tsv
allelic arm-report --counts results/counts.tsv --arms results/panel/arms.tsv \
  --mode rna-split --baseline chr2 --out results/arms
```

Use `--wasp` only for a BAM with the required tags. The packaged panel uses GRCh38. Use `arm-build-panel` for another assembly. Specify baseline autosomes appropriate for the study. The report checks coverage, gene counts and spatial breadth. It reports baseline failure or limited coverage explicitly. Use `rna-split` without WGS. The optional `dna` and `proxy-dna` modes use a separately annotated panel. A proxy can come from a different specimen. Keep its evidence label in the report.
