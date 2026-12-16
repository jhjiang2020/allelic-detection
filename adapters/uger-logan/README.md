# Logan scans on Broad UGER

This adapter runs `allelic logan-scan` as a UGER array, one task per run in a Logan plan. Each task streams its public unitig object from `s3://logan-pub` over anonymous HTTPS through `zstd` and the exact 31-mer scanner. Only matching rows and a completion record reach disk. Nothing is staged.

## Before you submit

1. Clone this repository onto shared storage, because compute nodes run `worker.sh` from there. Install the package into a Python environment the nodes can use, such as a conda env under shared storage. Copy `config.example.sh` next to your scan directory as `config.sh`, then fill in `ALLELIC_PYTHON`, `CXX` and `ZSTD`. RedHat8 workers have no system C++ compiler, so set `CXX` to a conda-forge `x86_64-conda-linux-gnu-c++`. Each task compiles the scanner into its own scratch directory and links the C++ runtime statically.
2. Write the plan from a focal manifest. This step reads only object headers:

   ```sh
   allelic logan-plan query.json --out plan.json            # every library in the manifest
   allelic logan-plan query.json --from-ledger ledger.tsv --out plan.json   # runs a hosted lookup did not finish
   ```

   For several sites over the same runs, pass one manifest per site and `--runs runs.txt`; each task then streams its run once for all sites. The cluster environment must be installed from a commit with multi-site support, because each task compiles the scanner from the installed package.

3. Read the plan's `total_bytes`, `missing` and `errors`. A plan above the scan budget (50 GB by default) needs a receipt. The person approving types the phrase: `allelic approve-logan --plan plan.json --receipt receipt.json`.

## Submit

Use cluster paths, not the workstation mount. Submit from a login host:

```sh
adapters/uger-logan/submit.sh --plan /shared/run/plan.json --out /shared/run/scan \
  --config /shared/run/config.sh --units 1-1          # pilot one task
adapters/uger-logan/submit.sh --plan /shared/run/plan.json --out /shared/run/scan \
  --config /shared/run/config.sh                       # the rest; completed runs are skipped
```

Each submission appends its job ID, task range and plan ID to `scan/submissions.tsv`. Logs go to `scan/logs/`. Watch for `scan/<run>/_SUCCESS` or `_FAILED` on the shared mount instead of polling `qstat`. When the array finishes, collect the results:

```sh
allelic logan-collect --plan plan.json --scan scan --out ranked.tsv --hits-dir hits
```

Set each library's `kmer.hits` to the matching `hits/<run>.hits.json` to carry abundance and object identity into `allelic scan` reports. Resubmitting the full range retries only the runs that failed.

## What a completed run means

A run is complete only when all of these hold: the streamed byte count equals the planned object size, the object's ETag is unchanged (the request uses `If-Match`), `zstd` exits 0 (it checks frame integrity), and the scanner prints its unitig total. A missing object (HTTP 404) is reported as `missing`, never as a run without hits.

## Reference run

On 24 November 2026, 53 rs62362364 ATAC runs (123.9 GB) streamed at a median of 46 MB/s per single-slot task. Scheduler wall clock came to about 0.79 slot-hours. Incoming transfer from the public bucket is not charged, but every byte still crosses the institutional network, so keep `MAX_CONCURRENT` modest.
