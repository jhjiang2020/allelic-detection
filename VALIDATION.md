# Validation record

The inputs come from two prior analyses of public human libraries. Expected focal counts and RNA arm calls were taken from the archived results before running the shared code. This validation used existing alignments, local HTTP range replay and cached sequence-index results. Public cohort FASTQs transferred during these tests totaled **0 bytes**.

## Focal counts

| Cached source | Comparison | Result |
|---|---|---|
| PRJNA1102756, donor 7 ATAC | Called-cell barcode lists, duplicate flags, endpoint collapse and pre-swap full-BAM counts | Buffer 2 REF / 7 ALT. oxLDL 1 REF / 12 ALT. The original indexed BAM and cached slice had identical overlapping SAM records in each library. |
| GSE210522, SRR20824723, RNA | One expressed panel site in the stored STAR BAM, checked against its archived post-WASP count row | 5 REF / 12 ALT |
| ENCSR000AKC, GM12878 H3K27ac ChIP | Native hg19, MAPQ ≥30, base quality ≥25 and duplicate flags. Compare the fragment counter with archived panel and pileup counts | At rs6518598, 3 REF / 0 ALT. At rs2531711, 0 REF / 1 ALT. |
| ENCSR000DZK, GM12878 Pol II ChIP | Same native loci, with missing base qualities | Both loci had overlapping records and zero usable allele counts. |

The two ATAC conditions share a donor. The ChIP observations have low depth. These cases test the counter and its handling of missing qualities. They do not establish a population effect or allele-specific enrichment. [Macrophage study](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1102756) · [RNA study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210522) · [H3K27ac experiment](https://www.encodeproject.org/experiments/ENCSR000AKC/) · [Pol II experiment](https://www.encodeproject.org/experiments/ENCSR000DZK/)

## Regional access and storage

The public macrophage archive listed seven original BAMs. The earlier study downloaded all seven (29.13 GB total) and created local indexes. A separate historical range-only prescreen also produced small slices. For the shared-repository test, a transport replay read exactly the requested byte ranges from cached copies. It exercised the production HTTPS range parser, BAI lookup, BGZF extraction and counter. Counts matched the local indexed queries. The byte totals below include the BAI and exclude network headers.

| Library | Cached source BAM | Range payload |
|---|---:|---:|
| SRR28754674, ATAC buffer | 4,029,268,758 B | 4,306,514 B |
| SRR28754671, ATAC oxLDL | 4,344,457,127 B | 4,385,655 B |
| SRR20824723, previously aligned RNA chromosome subset | 102,903,690 B | 1,402,211 B |
| ENCSR000AKC, ChIP | 558,819,243 B logical source size | 6,050,433 B |

The ChIP source cache contained sparse copies of selected remote blocks. It supported the H3K27ac range replay. The Pol II sparse copy lacked some requested blocks, so its counts were checked using the complete cached regional BAM. The tests also verified that the client refused an HTTP 200 full-object response before reading its body and stopped at a configured byte ceiling. [Recorded range payloads](examples/cached/range-validation.json)

A public BAM index was not established for the macrophage submissions. The RNA pilot generated its own BAM and BAI after raw alignment. A GEO or SRA accession alone therefore cannot guarantee cheap regional access. The same HTTPS index must be available to the operator, or the alignment and index must already be staged locally.

In the original storage audit, the ATAC run occupied 62.91 GB on Broad and identifiable workstation copies occupied 16.79 MB. RNA run trees, reports and tool caches occupied 16.61 GB on Broad and identifiable workstation copies occupied 41.39 MB. These were retained disk measurements, not peak scratch or transfer totals. The historical ATAC project also transferred 240.68 GB of Logan unitigs over 284 completed screens. Hosted query results and existing local unitig files avoid repeating those downloads.

## Logan stream scans

`tests/test_logan.py` serves small zstd unitig files from a local HTTP server in place of S3. The fixture unitigs are cut from the manifest's verified 61-base context. The tests cover:

- both unitig ID styles and the `km:f:` header;
- a stream truncated halfway, a changed ETag (HTTP 412) and a declared size that disagrees with the bytes served, each of which leaves no result and a `_FAILED` record;
- skipping completed runs on a rerun;
- the receipt required above the scan budget, and rejection of an edited plan;
- a hosted ledger that re-derives evidence from returned unitigs and never overwrites a completed allele;
- a submission queue that sends runs made public after the v1 cutoff to a local scan.

On 24 November 2026, `adapters/uger-logan` scanned three rs62362364 ATAC runs on Broad UGER (jobs 63348181 and 63348182): SRR17466744, SRR18455388 and SRR10858486, 3.17 GB in total. Each task took 21–24 seconds. A resubmission skipped the completed pilot. `logan-collect` reproduced the earlier hand-run scan exactly for all nine compared fields: windows, highest unitig means, unitig IDs, unitig totals, ETag and size. It also reproduced the two hosted ALT results, abundance 7.6 for SRR18455388 and 3.6 for SRR10858486.

## Focal fallback and approval

Three coronary ATAC runs came from GSE188422. Per-run hits were independently reconstructed from the distinct historical unitig window offsets, then checked against the archived summary. A fourth run came from GSE261697, whose screen recorded unavailable unitigs.

| Run | REF windows | ALT windows | Decision | Compressed FASTQ in selected plan |
|---|---:|---:|---|---:|
| SRR16865983 | 9 | 31 | Select | 12,980,923,626 B |
| SRR16865984 | 31 | 0 | Select | 14,333,370,104 B |
| SRR16866009 | 0 | 0 | No hit | — |
| SRR28353745 | — | — | Unavailable | — |

Only the first two runs enter the plan. The transfer estimate is **27,314,293,730 B** from the archived ENA file sizes. The original compiled scanner and the Python scanner also recovered all 31 windows for each allele from the cached positive-control probes. Those controls are software checks. The run-level evidence above comes from the archived unitig screens. [Coronary ATAC study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188422) · [Monocyte study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261697)

Both this plan and the 676,963,734 B RNA arm plan stopped before opening a raw file or launching an adapter when the receipt was missing, declined or invalid. A changed plan and a changed adapter configuration invalidated the previous receipt. The positive dispatch test used an explicitly simulated confirmation, an empty compressed test stream, and an executable test adapter that returned a cached BAM. An MD5 mismatch prevented publication. Live BWA/STAR raw alignment was outside this replay.

## RNA arm screen without donor DNA

The GRCh38 public panel was regenerated for chromosomes 2, 8 and 20. The shared counter read the cached indexed RNA alignment with its STAR WASP filter. All **38,387** post-filter site rows matched the archived public RNA counts after removing the optional DNA genotype annotation. Scoring the shipped counts with chromosome 2 as the baseline reproduced the original six-row `arms.tsv` byte for byte.

| Target arm | Independent genes | Fitted minor fraction | RNA-only result |
|---|---:|---:|---|
| 8p | 20 | 0.37 | Unresolved |
| 8q | 19 | 0.31 | Two-to-one-like |
| 20p | 21 | 0.31 | Two-to-one-like |
| 20q | 20 | 0.3333 | Two-to-one-like |

The two chromosome 2 arms supplied 19 and 27 calibration genes. The acquisition-policy test made the k-mer function fail on any invocation in arm mode. The arm plan succeeded without invoking it. [Archived arm statistics](examples/cached/expected-arms.tsv)

## Fixture contents and provenance

- ATAC slices contain only overlapping alignments. The example barcode lists contain the intersection of the original called cells and the cells present at the test locus. The hg38 focal windows matched both the indexed reference FASTA and UCSC reference DNA.
- The ChIP window matched the hg19 FASTA and a cached UCSC sequence response. Alignment headers retain reference names, lengths and read-group IDs. Site selection and expected counts came from the earlier comparison of three counters.
- The RNA count table contains public RNA evidence and population panel metadata. Every optional donor DNA field is missing. The population panel and original input checksums are under `allelic_detection/assets/grch38/`.
- Fragment rules and the C++ unitig scanner derive from `public-atac-allelic-imbalance`. GEO discovery, the expressed-SNP panel, RNA molecule splitting and the arm model derive from `public-rna-aneuploidy`. The repository has no runtime dependency on the original skill directories.
- For another machine, run the offline tests in the tutorial. They include both GEO joins, all focal assays, scoped k-mer evidence, approval checks, independent arm calls and the HTTP-range contract.
