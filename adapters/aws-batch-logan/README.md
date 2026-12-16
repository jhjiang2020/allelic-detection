# Logan scans on AWS Batch (Fargate)

Use this adapter when you have no UGER or other on-premise cluster. Each Batch array child runs `allelic logan-scan` for one plan run. It streams that run's public unitig object from `s3://logan-pub`, anonymously, and uploads only the run's small result folder to a prefix you own. Nothing in this directory creates AWS resources by itself. You run each command below in your own account.

## Where it runs and what it costs

- **Region:** run in `us-east-1`, where the Logan bucket is. Same-region reads from S3 have no transfer charge.
- **Network:** give tasks a public IP in a public subnet (as in `job-definition.json`), or a private subnet with an S3 **gateway** endpoint. Avoid sending the stream through a NAT gateway, which charges per GB processed.
- **Compute:** one vCPU and 4 GB per task is enough. Fargate bills vCPU-hours and GB-hours, and Fargate Spot is cheaper if interruptions are acceptable; Batch retries a failed child, and completed runs are skipped. For an estimate, multiply the plan's `total_bytes` by your measured seconds per byte. On UGER the reference run reached about 46 MB/s per task, so 124 GB took roughly 0.75 task-hours. Check current rates on the [Fargate pricing page](https://aws.amazon.com/fargate/pricing/).
- **Storage:** results are kilobytes per run. Nothing is staged.

## One-time setup

1. **Image.** Build it from the repository root and push it to ECR:

   ```sh
   docker build -f adapters/aws-batch-logan/Dockerfile -t allelic-logan .
   aws ecr create-repository --repository-name allelic-logan --region us-east-1
   # tag and push to <account>.dkr.ecr.us-east-1.amazonaws.com/allelic-logan:<tag>
   ```

   The image compiles the scanner at build time. Rebuild it from a commit with multi-site support before submitting a multi-site plan; an older image fails those runs and publishes no result.

2. **Task role** (`allelic-logan-task`). Grant `s3:GetObject` on the plan and receipt keys and `s3:PutObject` on the output prefix only. The public Logan bucket needs no permission. Grant nothing broader.
3. **Batch.** Create a Fargate (or Fargate Spot) compute environment and a job queue in `us-east-1`. Edit `<account>` and `<tag>` in `job-definition.json`, then register it:

   ```sh
   aws batch register-job-definition --cli-input-json file://adapters/aws-batch-logan/job-definition.json
   ```

## Run a plan

```sh
allelic logan-plan query.json --out plan.json          # HEAD requests only
aws s3 cp plan.json s3://<your-bucket>/<run>/plan.json
python adapters/aws-batch-logan/submit.py --plan plan.json \
  --plan-uri s3://<your-bucket>/<run>/plan.json --output-uri s3://<your-bucket>/<run>/scan \
  --job-queue <queue> --job-definition allelic-logan-scan             # dry run: prints the request
# add --execute to submit
aws s3 sync s3://<your-bucket>/<run>/scan scan/
allelic logan-collect --plan plan.json --scan scan --out ranked.tsv --hits-dir hits
```

A plan above the scan budget needs a receipt. Create it with `allelic approve-logan` (the person approving types the phrase), upload it, and pass `--receipt-uri`. Submit a one-run plan as a pilot before a large array. Each child starts with an empty disk, so resubmitting a plan rescans every run. To retry failures, list the runs that `logan-collect` reports as `failed` in a file, then make and submit a new plan with `allelic logan-plan query.json --runs failed.txt`.

The completion rules match the UGER adapter: streamed bytes equal the planned size, the ETag is unchanged, `zstd` exits 0, and the scanner prints its unitig total. Each child uploads `_SUCCESS` or `_FAILED` after its other files.
