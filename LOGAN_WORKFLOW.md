# Logan k-mer searches for public sequencing runs

Use this guide to find human ATAC-seq, RNA-seq or ChIP-seq runs that may contain both alleles of a single-nucleotide variant. Use aligned reads to measure allelic depth. The worked example uses rs62362364. Search settings, service behavior and cost estimates below were checked on 24 November 2026.

**A shortlist can be small.** The hosted search returns result tables. If you already have a BioSample ID, a direct Logan v1.2 scan needs only the unitig files for its selected runs. The estimate of **about 34 TB** applies when you choose to screen the entire eligible human ATAC-seq cohort on Broad UGER. S3 serves the files. The UGER worker reads each selected file in full and searches it. Streaming saves disk space, but every compressed input byte still crosses the network.

## Choose a starting point

| What you have | First action | What you get |
| --- | --- | --- |
| A BioSample, study or run | Resolve the sequencing runs and check for a compatible indexed alignment. | A count at the variant if regional access works. |
| A variant and no run list | Submit the reference (REF) and alternate (ALT) probes to hosted Logan-Search. Join the results by run ID and filter by assay. | Candidates from the hosted index, subject to its release date and result limits. |
| A defined cohort, such as all human ATAC runs | Select runs from ENA first. Check which Logan v1.2 unitig files exist and sum their sizes. | A cohort and a transfer estimate before you read any sequence. |

For a BioSample ID, use ENA to find the run accessions first. One BioSample can have several assays or sequencing runs. The repository discovery command accepts a GEO series, archive study, BioProject or run. Use taxon 9606 to select human samples. Use hg38 or another named assembly to verify the coordinate and REF allele. Keep the donor, treatment, assay, ChIP target and read layout with each run. [Discovery instructions](README.md#discover-libraries) · [ENA search guide](https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/advanced-search.html)

For a known run, `allelic scan` tries its configured alignment first. For a remote BAM, it needs a matching BAI, the correct native reference and a server that honors byte ranges. Its default limit is 32 MiB per run, including the index. If this works, use the regional count. Use the k-mer fallback only for a focal variant. RNA chromosome-arm screening uses a separate panel of sites. [Regional access and storage](VALIDATION.md#regional-access-and-storage)

## Search the hosted index

1. Generate the probes from a verified focal manifest. Each 61-base probe contains 31 overlapping 31-mers. Every window crosses the variant.

   ```sh
   allelic probes query.json --out probes
   ```

2. Submit `probes/ref.fa` and `probes/alt.fa` as separate jobs. The public service runs the queries and covers the search compute. The CLI prepares the probes and imports the results. An operator or an external batch script submits the jobs. The documented hosted index covers SRA releases through 2023. It accepts one sequence per job, up to 2,500 bases. Save the two session IDs, search groups, threshold, hit limit and exports. The site retains sessions for one month. [Logan-Search documentation](https://docs.logan-search.org/)
3. For accession-free discovery, join the exports by run ID and inspect species and assay. The rs62362364 pilot used the human groups and a 25% minimum window match. Each export reached the configured cap of 20,000. All 20,000 REF hits matched every REF window. Filtering the two exports gave 409 human ATAC, RNA and ChIP runs with hits for both alleles. An ATAC filter applied after export cannot recover omitted runs.
4. To use the result with a run manifest, import the two tables. Each needs an `acc` column and a fractional `kmer_coverage` column. Set `hosted_hits` to the resulting file in the manifest, then scan into a fresh output directory. A missing run in a capped export is unresolved.

   ```sh
   allelic import-hosted query.json --query probes/query.json \
     --ref ref.csv --alt alt.csv --out hosted.json
   # Set hosted_hits in query.json to the path of hosted.json before this step.
   mkdir -p results
   allelic scan query.json --out results/focal
   ```

### Handle per-run lookup failures

To estimate allele abundance, request matching **unitigs** for a returned run. A unitig is a sequence assembled from overlapping k-mers. Check the run ID, then verify exact allele-spanning 31-mers in the returned sequences on both strands.

| Observed result | Action |
| --- | --- |
| The server returned `Timeout (100s)` for the REF lookup of SRR26550024 and the ALT lookup of SRR21927310. | Mark the affected lookup **unresolved**. A longer client wait cannot extend a job the server has ended. Use the run’s v1.2 unitigs if the result matters. |
| One allele lookup completed and the other failed. | Keep the successful evidence and mark the run **partial**. Save status by run and allele so a retry does not repeat completed work. |
| The service reported `Blast alignment failure` but returned three unitig rows for the REF lookup of SRR23470170. | Verify exact k-mers in the returned sequences. Record the optional alignment failure separately. |

The observed 100-second timeout applied to individual unitig lookups in a hosted ATAC batch. The initial search across the index is a separate job. Poll the existing job ID where possible. Back off on temporary service errors and respect any retry interval the service supplies.

## Scan a Logan v1.2 file on Broad UGER

Logan v1.2 includes public runs through 31 December 2025. The public S3 bucket stores one compressed unitig FASTA per available run. A BAM-only submission can have a unitig file. You can screen it without obtaining FASTQ or aligning reads. [Logan v1.2 release](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md) · [Unitig access and format](https://github.com/IndexThePlanet/Logan/blob/main/Unitigs.md)

1. For an assay-wide screen, select runs with human taxon 9606, library strategy `ATAC-seq` and first public date on or before the release cutoff. Review unusual multiome assay labels if they are in scope. For a known BioSample, select only its relevant runs.
2. Read the object headers and total the compressed bytes for files you still need. Record missing files separately. Review the volume before starting a large batch. For example, this command returns the size in bytes for one run without downloading the file.

   ```sh
   aws s3api head-object --no-sign-request --region us-east-1 \
     --bucket logan-pub --key u/SRR28754671/SRR28754671.unitigs.fa.zst \
     --query ContentLength --output text
   ```

3. For a direct scan, stream the compressed object through `zstd` and the scanner on a compute node. Both alleles share one read of the file. The example below uses Bash, the AWS CLI, `jq`, `zstd` and a C++17 compiler. Run it from the repository root. Use a fresh output directory. The example object is about 248 MB.

   ```bash
   set -euo pipefail
   out=results/logan-SRR28754671
   mkdir -p "$out"
   allelic probes examples/cached/atac.json --out "$out/probes"
   c++ -std=c++17 -O3 tools/scan_unitigs.cpp -o "$out/scan_unitigs"
   ref_window=$(awk '!/^>/ {printf "%s", $0}' "$out/probes/ref.fa")
   alt_base=$(jq -er '.variant.alt' "$out/probes/query.json")
   run=SRR28754671
   aws s3 cp "s3://logan-pub/u/$run/$run.unitigs.fa.zst" - \
     --no-sign-request --region us-east-1 --only-show-errors |
     zstd -dc | "$out/scan_unitigs" "$ref_window" "$alt_base" > "$out/hits.tsv.part"
   mv "$out/hits.tsv.part" "$out/hits.tsv"
   ```

4. Keep the run ID, probe key, object identity, exact window offsets, matched unitig IDs, abundance and completion status. Record **no match** only after the full stream and scanner finish successfully. The final rename in the example prevents a partial output from appearing complete.

**Current CLI behavior.** Streaming as shown above is a separate batch step. The built-in fallback reads local `kmer.unitigs`, a saved `kmer.hits` JSON, or imported hosted coverage. That branch requires a nonempty `raw` list after regional counting is unavailable. For a BAM-only manifest without raw-file entries, run the unitig scan separately. The scanner’s row-level TSV and the CLI’s cached hit JSON have different schemas. [Focal workflow](allelic_detection/workflow.py) · [Cached evidence reader](allelic_detection/kmer.py) · [Unitig scanner](tools/scan_unitigs.cpp)

## Budget for transfer, compute and storage

| Run location | Who pays for compute | Transfer and storage |
| --- | --- | --- |
| Hosted Logan-Search | The service covers its search compute. | The lab transfers the probes and results and stores its own exports. |
| Broad UGER | The lab uses its UGER compute allocation. | Budget **$0 for incoming data transfer** under this project’s arrangement. Anonymous reads from the Logan bucket incur no AWS source-bucket egress charge to the lab. The full byte stream still crosses the institutional network. Budget for retained storage and any applicable scratch charges. |
| AWS workers in `us-east-1` | The lab’s AWS account pays for the workers. | Direct, same-region S3 transfer through a free gateway endpoint costs $0. A paid NAT gateway can add per-GB processing fees. Pay for any storage retained in the lab’s account. |

[Public Logan bucket](https://registry.opendata.aws/pasteur-logan/) · [AWS requester billing](https://docs.aws.amazon.com/AmazonS3/latest/userguide/RequesterPaysBuckets.html) · [S3 transfer pricing](https://aws.amazon.com/s3/faqs/) · [Gateway endpoint pricing](https://docs.aws.amazon.com/vpc/latest/privatelink/vpc-endpoints-s3.html)

| Scope | Compressed data | What the number measures |
| --- | ---: | --- |
| Hosted rs62362364 discovery | 10.7 MB | Size of both full result tables after local compression. |
| Seven known macrophage ATAC runs | 1.87 GB | Combined unitig input for four donors. |
| 79 shortlisted ATAC runs | 194.5 GB | Combined unitig input. These runs are included in the 391 below. |
| 391 runs across ATAC, RNA and ChIP | 590.8 GB | Combined unitig input for runs lacking an individual fragment count in the pilot. |
| Human runs labeled ATAC-seq through the v1.2 cutoff | About 34.3 TB | Estimated input for one complete pass. Rough sampling interval 21–51 TB. |

The estimates use decimal GB and TB. ENA returned 109,775 eligible run IDs. In a random sample of 128 IDs, 115 unitig objects were available and 13 returned HTTP 404. The 34.3 TB estimate applies to the full assay-wide cohort. Use the object sizes for the specific runs when starting with a BioSample.

- **Network time.** At a sustained 1 Gbit/s, transferring 34.3 TB takes at least 76 hours. A shared link or retries can extend that time.
- **Compute.** At an assumed end-to-end rate of 25–50 MB/s per worker, the scan uses about 190–380 worker-hours. Sixteen workers could finish in 12–24 hours only with enough aggregate bandwidth. Compute cost is allocated slot-hours multiplied by the project’s slot-hour rate. Multiply worker-hours by the slots reserved per worker. Benchmark representative runs before assigning a dollar budget.
- **Storage.** Retained storage cost is average GB multiplied by months and the project’s GB-month rate. Caching all inputs for one month would use about 34,300 GB-months. Streaming needs buffers and output storage. Staging on scratch also needs room for the largest files processed at the same time.

## Interpret the evidence and approve follow-up

Keep three values distinct. **Window coverage** is the fraction of allele-specific query k-mers found. **Unitig abundance** is an approximate mean k-mer count across a matching unitig. For the shortlist, use the highest mean from verified matching unitigs for each allele. Adding the scores of overlapping windows can count the same evidence many times. **Allelic depth** comes from quality-filtered aligned fragments or eligible RNA molecules.

The seven human monocyte-derived macrophage ATAC runs in PRJNA1102756 became public on 30 June 2024. They had BAM submissions and v1.2 unitigs. The older hosted search missed them. Two libraries show why rare or missing REF evidence needs careful review. [ENA study](https://www.ebi.ac.uk/ena/browser/view/PRJNA1102756)

| Run | Sample | Matched windows, REF / ALT (31 possible per allele) | Highest unitig mean, REF / ALT | BAM fragments after allele-swap check, REF / ALT |
| --- | --- | --- | --- | --- |
| SRR28754675 | Donor 6, buffer | 20 / 31 | 2.8 / 15.4 | 1 / 9 |
| SRR28754671 | Donor 7, oxLDL | 0 / 31 | No match / 20.4 | 1 / 12 |

For review, rank complete two-allele matches by the lower of the two abundance estimates, then by matched windows. Retain one-allele runs when another library supports the other allele in the same donor. A pooled library can contain alleles from different donors. Use independent matched DNA when a confirmed donor genotype is required.

For a shortlisted library, check again for a usable regional alignment. If raw alignment is needed, review `raw-plan.json` for run membership, file sizes, checksums and cached inputs. A hit on either allele can enter this plan. Budget separately for FASTQ staging, alignment, sorting and output storage. One validated coronary ATAC example proposed **27.31 GB of compressed FASTQs for two runs**. A human must approve the selected raw plan before the separate alignment command can stage reads or begin alignment. [Approval procedure](README.md#approve-a-raw-alignment) · [Validation example](VALIDATION.md#focal-fallback-and-approval)
