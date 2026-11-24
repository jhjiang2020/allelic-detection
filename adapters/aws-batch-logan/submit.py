#!/usr/bin/env python3
"""Submit a Logan plan to AWS Batch as one array job. Dry run unless --execute.

  submit.py --plan plan.json --plan-uri s3://b/run/plan.json --output-uri s3://b/run/scan \
            --job-queue QUEUE --job-definition allelic-logan-scan [--receipt-uri s3://...] [--execute]

The plan must already be uploaded to --plan-uri; the local copy is read only to
size the array and to show what will be streamed. Download results with
`aws s3 sync <output-uri> scan/` and run `allelic logan-collect`.
"""

import argparse
import json
import sys
from pathlib import Path


def main(argv=None):
    p = argparse.ArgumentParser()
    for name in ("plan", "plan-uri", "output-uri", "job-queue", "job-definition"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--receipt-uri")
    p.add_argument("--name", default="allelic-logan")
    p.add_argument("--region", default="us-east-1")
    p.add_argument("--execute", action="store_true")
    a = p.parse_args(argv)
    plan = json.loads(Path(a.plan).read_text())
    n = len(plan["runs"])
    env = [{"name": "PLAN_URI", "value": a.plan_uri}, {"name": "OUTPUT_URI", "value": a.output_uri}]
    if a.receipt_uri:
        env.append({"name": "RECEIPT_URI", "value": a.receipt_uri})
    request = dict(
        jobName=a.name,
        jobQueue=a.job_queue,
        jobDefinition=a.job_definition,
        containerOverrides={"environment": env},
        **({"arrayProperties": {"size": n}} if n > 1 else {}),
    )
    print(f"plan {plan['plan_id'][:16]}: {n} runs, {plan['total_bytes']:,} bytes, {plan['missing']} missing",
          file=sys.stderr)
    if not a.execute:
        print(json.dumps(request, indent=2))
        print("dry run; add --execute to submit", file=sys.stderr)
        return 0
    import boto3

    job = boto3.client("batch", region_name=a.region).submit_job(**request)
    print(job["jobId"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
