"""The only path that opens FASTQs or invokes an alignment adapter."""

import hashlib
import json
import re
import subprocess
import sys
import urllib.request
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlparse

from .arm.result_files import directory_output
from .common import asset, digest, read_json
from .ld_proxies import _ssl_context


def make_plan(m, base, selected):
    runs = []
    known = unknown = cached = 0
    for lib in selected:
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", lib["run"]):
            raise ValueError("invalid run identifier")
        files = []
        for f in lib["raw"]:
            row = {k: f.get(k) for k in ("url", "bytes", "md5")}
            if f.get("local"):
                row["local"] = str(asset(base, f["local"]).resolve())
            if (
                not row.get("local")
                and urlparse(row.get("url") or "").scheme != "https"
            ):
                raise ValueError("raw file requires an HTTPS URL or a local path")
            size = row["bytes"]
            if size is None:
                unknown += 1
            elif type(size) is not int or size <= 0:
                raise ValueError("invalid raw file size")
            elif row.get("local"):
                cached += size
            else:
                known += size
            files.append(row)
        runs.append(
            dict(
                run=lib["run"],
                assay=lib["assay"],
                layout=lib["layout"],
                cell_resolved=bool(lib.get("cell_resolved") or lib.get("barcodes")),
                files=files,
            )
        )
    plan = dict(
        schema=1,
        mode=m["mode"],
        query=m.get("variant") if m["mode"] == "focal" else m.get("chromosomes"),
        assembly=m["variant"]["assembly"] if m["mode"] == "focal" else m["assembly"],
        manifest_digest=digest(m),
        runs=runs,
        known_bytes=known,
        unknown_files=unknown,
        cached_bytes=cached,
    )
    return dict(**plan, plan_id=digest(plan))


def check_plan(plan):
    payload = dict(plan)
    key = payload.pop("plan_id")
    if digest(payload) != key or not payload["runs"]:
        raise ValueError("invalid or empty raw plan")
    if payload["unknown_files"] or any(
        not re.fullmatch("[0-9a-fA-F]{32}", str(f.get("md5")))
        for run in payload["runs"]
        for f in run["files"]
    ):
        raise ValueError("complete the file sizes and ENA MD5s and issue a new plan")
    return key


def binding(plan, adapter, config):
    return dict(
        plan_id=check_plan(plan),
        adapter_sha256=hashlib.sha256(Path(adapter).read_bytes()).hexdigest(),
        config_sha256=hashlib.sha256(Path(config).read_bytes()).hexdigest(),
    )


def approve(plan_path, adapter, config, receipt, ask=input):
    plan = read_json(plan_path)
    scope = binding(plan, adapter, config)
    phrase = "ALIGN " + digest(scope)[:16]
    print(
        f"Runs: {', '.join(r['run'] for r in plan['runs'])}. Transfer: {plan['known_bytes']:,} bytes. "
        f"Cached inputs: {plan['cached_bytes']:,} bytes.\nAdapter: {adapter}\nConfiguration: {config}",
        file=sys.stderr,
    )
    if ask(f"Type {phrase} to approve this raw alignment: ").strip() != phrase:
        raise ValueError("raw alignment not approved")
    with Path(receipt).open("x") as f:
        json.dump(scope, f, indent=2)


@contextmanager
def source_file(f):
    if f.get("local"):
        stream = Path(f["local"]).open("rb")
    else:
        if urlparse(f["url"]).scheme != "https":
            raise ValueError("expected HTTPS for reads")
        stream = urllib.request.urlopen(f["url"], context=_ssl_context(), timeout=90)
    with stream:
        yield stream


def stage(f, destination):
    md5 = hashlib.md5()
    remaining = f["bytes"]
    with source_file(f) as src, destination.open("xb") as out:
        while remaining:
            data = src.read(min(1 << 20, remaining))
            if not data:
                raise ValueError("short FASTQ transfer")
            remaining -= len(data)
            md5.update(data)
            out.write(data)
        if src.read(1) or md5.hexdigest() != f["md5"].lower():
            raise ValueError("FASTQ size or MD5 mismatch")


def align(plan_path, adapter, config, receipt, out):
    plan = read_json(plan_path)
    authorization = read_json(receipt)
    if authorization != binding(plan, adapter, config):
        raise ValueError("approval does not cover this plan, adapter and configuration")
    adapter, config = Path(adapter).resolve(), Path(config).resolve()
    with directory_output(out) as staging:
        # Snapshot the approved bytes so later edits cannot change an in-flight job.
        runner = staging / ".adapter"
        settings = staging / ".config.json"
        runner.write_bytes(adapter.read_bytes())
        runner.chmod(0o700)
        settings.write_bytes(config.read_bytes())
        if binding(plan, runner, settings) != authorization:
            raise ValueError("adapter or configuration changed during preflight")
        used = Path(str(receipt) + ".used")
        if used.exists():
            raise ValueError(
                "receipt already used; obtain approval for another transfer"
            )
        # Check every library before opening the first FASTQ.
        for run in plan["runs"]:
            job = staging / "preflight.json"
            job.write_text(
                json.dumps(
                    {
                        **run,
                        "config": str(settings.resolve()),
                        "mode": plan["mode"],
                        "query": plan["query"],
                        "assembly": plan["assembly"],
                    }
                )
            )
            subprocess.run(
                [str(runner.resolve()), "--check", str(job.resolve())], check=True
            )
            job.unlink()
        with used.open("x") as marker:
            json.dump({"plan_id": plan["plan_id"]}, marker)
        for run in plan["runs"]:
            work = staging / run["run"]
            work.mkdir()
            reads = []
            for i, file in enumerate(run["files"], 1):
                path = work / f"read{i}.fastq.gz"
                stage(file, path)
                reads.append(str(path.resolve()))
            job = work / "job.json"
            job.write_text(
                json.dumps(
                    {
                        **run,
                        "reads": reads,
                        "config": str(settings.resolve()),
                        "mode": plan["mode"],
                        "query": plan["query"],
                        "assembly": plan["assembly"],
                        "out_bam": str((work / "aligned.bam").resolve()),
                    }
                )
            )
            subprocess.run([str(runner.resolve()), str(job.resolve())], check=True)
            import pysam

            with pysam.AlignmentFile(
                str(work / "aligned.bam"), require_index=True
            ) as bam:
                if not bam.references or not bam.has_index():
                    raise ValueError(
                        "adapter must produce an indexed coordinate-sorted BAM"
                    )
            for path in reads:
                Path(path).unlink()
            job.unlink()
        runner.unlink()
        settings.unlink()
        (staging / "provenance.json").write_text(
            json.dumps({"plan": plan, "approval": authorization}, indent=2)
        )
