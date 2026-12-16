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

## Choose a Logan mode

| Mode | Index | Who runs it | Commands | Use it when |
| --- | --- | --- | --- | --- |
| **Hosted** | Logan v1, SRA through 10 December 2023 | An operator, in the Logan-Search dashboard | `probes`, `hosted-queue`, `hosted-ledger`, `import-hosted` | You have a variant and no run list, or you want abundance for a small shortlist. |
| **Local stream** | Logan v1.2, SRA through 31 December 2025 | Your workstation or cluster | `logan-plan`, `approve-logan`, `logan-scan`, `logan-collect` | A hosted lookup timed out, the run went public after the v1 cutoff, or you have a defined run list. |
| **AWS worker** | Logan v1.2 | AWS Batch on Fargate in your account | `logan-plan`, then `adapters/aws-batch-logan` | You have no UGER or other on-premise cluster. |

Logan-Search documents no programmatic API and no rate limits. The tool therefore never contacts it. It prepares probes, a paced submission sheet and a status ledger. Logan v1 and v1.2 store unitigs at the same path, `s3://logan-pub/u/<run>/<run>.unitigs.fa.zst`, so a local scan records each object's ETag, Last-Modified time and size to identify the file it read.

## Search the hosted index

1. Generate the probes from a verified focal manifest. Each 61-base probe contains 31 overlapping 31-mers. Every window crosses the variant.

   ```sh
   allelic probes query.json --out probes
   ```

2. Submit `probes/ref.fa` and `probes/alt.fa` as separate jobs. The public service runs the queries and covers the search compute. The CLI prepares the probes and imports the results. An operator submits the jobs in the dashboard. The documented hosted index covers SRA releases through 2023. It accepts one sequence per job, up to 2,500 bases. Save the two session IDs, search groups, threshold, hit limit and exports. The site retains sessions for one month. [Logan-Search documentation](https://docs.logan-search.org/)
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

Keep the lookups in a ledger with one status per run and allele. `hosted-queue` writes a submission sheet that lists small objects first and records conservative pacing: one job in flight, at least 60 seconds between submissions, and a 15-minute pause after three consecutive failures. Runs with a `first_public` date after the v1 cutoff are listed for a local scan instead. Record each result with `hosted-ledger`. For a returned lookup, pass the unitig FASTA the service returned. The tool re-derives the matched windows and the highest abundance itself, with the same rule as a local scan. A completed allele is never overwritten.

```sh
allelic hosted-queue query.json --ledger ledger.tsv --out queue.tsv
allelic hosted-ledger query.json --ledger ledger.tsv --run SRR26550024 --allele ref --status timeout
allelic hosted-ledger query.json --ledger ledger.tsv --run SRR7450383 --allele alt --export SRR7450383.alt.fa
allelic logan-plan query.json --from-ledger ledger.tsv --out plan.json    # unfinished runs go to a local scan
```

## Scan Logan v1.2 files locally

Logan v1.2 includes public runs through 31 December 2025. The public S3 bucket stores one compressed unitig FASTA per available run. A BAM-only submission can have a unitig file. You can screen it without obtaining FASTQ or aligning reads. [Logan v1.2 release](https://github.com/IndexThePlanet/Logan/blob/main/Stats-v1.2.md) · [Unitig access and format](https://github.com/IndexThePlanet/Logan/blob/main/Unitigs.md)

1. Select the runs. For an assay-wide screen, select human taxon 9606, library strategy `ATAC-seq` and a first public date on or before the release cutoff. Review unusual multiome assay labels if they are in scope. For a known BioSample, select only its relevant runs.
2. Plan the scan. `logan-plan` reads only object headers. It records each object's size, ETag and Last-Modified time. A missing object (HTTP 404) is reported as missing, never as a run without hits. The plan carries the verified 61-base context, so every later step uses the same probes.

   ```sh
   allelic logan-plan query.json --out plan.json                # every library in the manifest
   allelic logan-plan query.json --runs runs.txt --out plan.json
   ```

   To screen several sites over the same runs, pass one verified focal manifest per site. The result is one multi-site plan (schema 2, kind `logan_multisite_scan`). Each run is streamed once and matched against every site, so `total_bytes` counts each run once and one approval covers all sites. `approve-logan` lists every site before the phrase. A plan with one manifest is the unchanged schema-1 plan. Tools built before multi-site support refuse a schema-2 plan instead of misreading it.

   ```sh
   allelic logan-plan site_a.json site_b.json site_c.json --runs runs.txt --out plan.json
   ```

3. Review the plan's `total_bytes`, `missing` and `errors`. A plan above the scan budget (50 GB by default, `--budget-bytes`) needs a receipt. The person approving the transfer types the phrase that `allelic approve-logan --plan plan.json --receipt receipt.json` displays.
4. Scan. Each unit is one run. `logan-scan` streams the object through `zstd -dc` into the compiled exact 31-mer scanner and tests both alleles in one pass. It keeps only matching rows. It builds the scanner from the packaged source with `$CXX` unless you pass `--scanner`. Completed runs are skipped on a rerun.

   ```sh
   allelic logan-scan --plan plan.json --out scan --workers 4     # workstation
   adapters/uger-logan/submit.sh --plan plan.json --out scan --config config.sh --units 1-1   # UGER pilot
   ```

   On Broad UGER, use [the UGER adapter](adapters/uger-logan/README.md). It submits one array task per run, and RedHat8 workers need a conda-forge compiler. Without a cluster, use [the AWS Batch adapter](adapters/aws-batch-logan/README.md).
5. Collect. `logan-collect` ranks completed runs: weaker-allele abundance first, then weaker-allele window count, then stronger-allele abundance, then run ID. It writes a hits JSON per run. Set a library's `kmer.hits` to that file, and `allelic scan` reports its windows, highest unitig means and the object read.

   ```sh
   allelic logan-collect --plan plan.json --scan scan --out ranked.tsv --hits-dir hits
   ```

   For a multi-site plan, `ranked.tsv` has one row per run per site, with the same columns plus `site` after `run`, ranked within each site. Hits JSON goes to `hits/<site>/<run>.hits.json` and carries that site's own `probe_key`, so it serves as `kmer.hits` in that site's focal manifest.

A run counts as complete only when four checks pass. The streamed bytes equal the planned size. The object is unchanged, because the request uses `If-Match` with the planned ETag. `zstd` exits 0, which verifies frame integrity. The scanner prints its unitig total. Otherwise the run is marked `failed` with the reason, and no result file is published. The scanner accepts both header forms, `ka:f:` and the `km:f:` that some large files carry. It prefixes unitig IDs with the run accession only when they lack it.

In the rs62362364 test, the hosted lookup timed out for 53 ATAC runs. Streaming their v1.2 objects on UGER read 123.9 GB at a median of 46 MB/s per task, about 0.79 slot-hours in all. For two runs, the hosted ALT result was also available, and the scan reproduced its unitig IDs, abundances and window counts exactly.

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
