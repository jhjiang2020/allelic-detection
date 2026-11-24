#!/usr/bin/env python3
"""One AWS Batch array child = one Logan plan run.

Environment (set by submit.py):
  PLAN_URI    s3://bucket/prefix/plan.json in the user's own account
  OUTPUT_URI  s3://bucket/prefix/scan     where <run>/ results are written
  RECEIPT_URI optional s3:// receipt for plans above the scan budget
  AWS_BATCH_JOB_ARRAY_INDEX  0-based, supplied by Batch

The Logan object is read anonymously from the public bucket and streamed; only
the run's small result folder is uploaded, with _SUCCESS or _FAILED last.
"""

import os
import subprocess
import sys
from pathlib import Path
from urllib.parse import urlparse

import boto3

s3 = boto3.client("s3")


def split(uri):
    u = urlparse(uri)
    if u.scheme != "s3":
        raise SystemExit(f"expected an s3:// URI: {uri}")
    return u.netloc, u.path.lstrip("/")


def main():
    index = int(os.environ.get("AWS_BATCH_JOB_ARRAY_INDEX", "0")) + 1
    work = Path("/tmp/work")
    work.mkdir(parents=True, exist_ok=True)
    plan = work / "plan.json"
    s3.download_file(*split(os.environ["PLAN_URI"]), str(plan))
    args = [sys.executable, "-m", "allelic_detection", "logan-scan", "--plan", str(plan),
            "--out", str(work / "scan"), "--unit", str(index), "--scanner", "/usr/local/bin/scan_unitigs"]
    if os.environ.get("RECEIPT_URI"):
        receipt = work / "receipt.json"
        s3.download_file(*split(os.environ["RECEIPT_URI"]), str(receipt))
        args += ["--receipt", str(receipt)]
    code = subprocess.run(args).returncode
    bucket, prefix = split(os.environ["OUTPUT_URI"])
    for folder in (work / "scan").iterdir() if (work / "scan").exists() else []:
        if not folder.is_dir() or folder.name.startswith("."):
            continue
        files = sorted(folder.iterdir(), key=lambda p: p.name in ("_SUCCESS", "_FAILED"))
        for f in files:  # completion markers go last, so a reader never sees a half-written run
            s3.upload_file(str(f), bucket, f"{prefix.rstrip('/')}/{folder.name}/{f.name}")
    return code


if __name__ == "__main__":
    sys.exit(main())
