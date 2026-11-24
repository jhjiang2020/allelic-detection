"""Plan and run streamed scans of public Logan unitig objects for one focal SNV.

`plan` checks each selected run's object with an HTTP HEAD request and records
its size, ETag and Last-Modified time. Logan v1 and v1.2 share the object path,
so this identity, not the URL, says which file was read. `scan_unit` streams one
object through `zstd -dc` into the compiled exact 31-mer scanner, keeping only
the matching rows. A run is complete only when the streamed bytes equal the
planned size, the object is unchanged, zstd exits 0 and the scanner reports its
unitig total. `collect` turns completed runs into a ranked table and per-run
hits JSON that `allelic scan` can read.
"""

import csv
import http.client
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from importlib.resources import files
from pathlib import Path

from .common import digest, read_json
from .kmer import canonical, probe_key
from .ld_proxies import _ssl_context

BUCKET_URL = os.environ.get(
    "ALLELIC_LOGAN_URL", "https://s3.amazonaws.com/logan-pub/u/{run}/{run}.unitigs.fa.zst"
)
RUN_ID = re.compile(r"[SED]RR\d{6,}")
ABUNDANCE = re.compile(r"\bk[am]:f:([0-9.eE+-]+)")  # km:f: is a documented Logan header bug
HOSTED_INDEX_CUTOFF = "2023-12-10"  # Logan v1, the release behind Logan-Search
DEFAULT_BUDGET = 50 * 10**9
CHUNK = 1 << 20


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def object_url(run):
    if not RUN_ID.fullmatch(run):
        raise ValueError(f"not an SRA/ENA/DDBJ run accession: {run}")
    return BUCKET_URL.format(run=run)


def _open(req, timeout=60):
    return urllib.request.urlopen(req, context=_ssl_context(), timeout=timeout)


def head(run, attempts=4, opener=None):
    """Object identity without reading its body. 404/403 means no object, not no hit."""
    opener = opener or _open
    url = object_url(run)
    for attempt in range(attempts):
        try:
            with opener(urllib.request.Request(url, method="HEAD")) as r:
                return dict(
                    run=run,
                    url=url,
                    status="ok",
                    bytes=int(r.headers["Content-Length"]),
                    etag=r.headers.get("ETag", "").strip('"'),
                    last_modified=r.headers.get("Last-Modified", ""),
                )
        except urllib.error.HTTPError as exc:
            if exc.code in (403, 404):
                return dict(run=run, url=url, status="missing", bytes=None)
            if exc.code < 500 or attempt == attempts - 1:
                return dict(run=run, url=url, status=f"error: HTTP {exc.code}", bytes=None)
        except (urllib.error.URLError, OSError, http.client.HTTPException) as exc:
            if attempt == attempts - 1:
                return dict(run=run, url=url, status=f"error: {exc}", bytes=None)
        time.sleep(2**attempt)


def make_plan(variant, context, runs, release_hint="v1.2", heads=None):
    """`heads` (run -> head() result) lets tests and callers supply identities."""
    if len(context) != 61 or context[30] != variant["ref"]:
        raise ValueError("need a verified 61-base context centred on REF")
    runs = list(dict.fromkeys(runs))
    if not runs:
        raise ValueError("no runs selected")
    entries = [(heads or {}).get(r) or head(r) for r in runs]
    ok = [e for e in entries if e["status"] == "ok"]
    plan = dict(
        schema=1,
        kind="logan_stream_scan",
        release_hint=release_hint,
        variant={k: variant[k] for k in ("assembly", "chrom", "pos", "ref", "alt")},
        context=context,
        probe_key=probe_key(variant, context),
        created_utc=now(),
        runs=entries,
        total_bytes=sum(e["bytes"] for e in ok),
        missing=sum(e["status"] == "missing" for e in entries),
        errors=sum(e["status"].startswith("error") for e in entries),
    )
    return dict(**plan, plan_id=digest(plan))


def check_plan(plan):
    payload = dict(plan)
    key = payload.pop("plan_id", None)
    if payload.get("kind") != "logan_stream_scan" or digest(payload) != key:
        raise ValueError("invalid or edited Logan plan; generate a new one")
    return key


def approve(plan_path, receipt, ask=input):
    plan = read_json(plan_path)
    key = check_plan(plan)
    phrase = "SCAN " + key[:16]
    ok = [e for e in plan["runs"] if e["status"] == "ok"]
    print(
        f"Runs to stream: {len(ok)} ({plan['missing']} without an object). "
        f"Compressed transfer: {plan['total_bytes']:,} bytes.",
        file=sys.stderr,
    )
    if ask(f"Type {phrase} to approve this Logan scan: ").strip() != phrase:
        raise ValueError("Logan scan not approved")
    with Path(receipt).open("x") as f:
        json.dump(dict(plan_id=key, total_bytes=plan["total_bytes"]), f, indent=2)


def authorize(plan, budget, receipt):
    key = check_plan(plan)
    if plan["total_bytes"] <= budget:
        return
    if not receipt:
        raise ValueError(
            f"plan transfers {plan['total_bytes']:,} bytes, above the {budget:,}-byte budget; "
            "run `allelic approve-logan` and pass --receipt"
        )
    if read_json(receipt) != dict(plan_id=key, total_bytes=plan["total_bytes"]):
        raise ValueError("receipt does not cover this plan")


def build_scanner(dest, cxx=None):
    """Compile the packaged scanner. RedHat8 UGER workers need CXX set to a conda-forge g++."""
    dest = Path(dest)
    source = files("allelic_detection").joinpath("assets/scan_unitigs.cpp")
    cxx = cxx or os.environ.get("CXX") or "c++"
    base = [cxx, "-std=c++17", "-O3", str(source), "-o", str(dest)]
    # Static C++ runtime keeps the binary independent of the compiler's env; clang may refuse it.
    for cmd in (base[:3] + ["-static-libstdc++", "-static-libgcc"] + base[3:], base):
        if subprocess.run(cmd, capture_output=True).returncode == 0:
            break
    else:
        raise ValueError(f"could not compile the unitig scanner with {cxx}")
    check_scanner(dest)
    return dest


def check_scanner(path):
    probe = subprocess.run([str(path)], capture_output=True)
    if probe.returncode != 2 or b"Usage" not in probe.stderr:
        raise ValueError(f"unitig scanner did not run: {path}")


def parse_hits(path, run):
    with open(path) as fh:
        rows = csv.DictReader(fh, delimiter="\t")
        if not {"unitig", "abundance_annotation", "ref_windows", "alt_windows"} <= set(rows.fieldnames or []):
            raise ValueError("unexpected scanner output")
        return parse_rows(rows, run)


def parse_rows(rows, run):
    """Union window offsets per allele; keep the highest abundance per allele, never a sum."""
    out = dict(ref_offsets=set(), alt_offsets=set(), ref_max=None, alt_max=None,
               ref_unitigs=[], alt_unitigs=[], both=0)
    for row in rows:
        uid = row["unitig"] if row["unitig"].startswith(run + "_") else f"{run}_{row['unitig']}"
        m = ABUNDANCE.search(row["abundance_annotation"])
        value = float(m.group(1)) if m else None
        if row["ref_windows"] and row["alt_windows"]:
            out["both"] += 1
        for allele in ("ref", "alt"):
            offsets = row[f"{allele}_windows"]
            if not offsets:
                continue
            out[f"{allele}_offsets"].update(int(x) for x in offsets.split(","))
            out[f"{allele}_unitigs"].append(uid)
            best = out[f"{allele}_max"]
            if value is not None and (best is None or value > best):
                out[f"{allele}_max"] = value
    if any(not 0 <= o < 31 for o in out["ref_offsets"] | out["alt_offsets"]):
        raise ValueError("window offset outside the 31-mer query")
    return out


def _fail(folder, reason):
    (folder / "hits.tsv.part").unlink(missing_ok=True)
    (folder / "_FAILED").write_text(reason + "\n")
    return dict(status="failed", reason=reason)


def scan_unit(plan, index, out, scanner, opener=None, zstd="zstd"):
    """Stream plan run `index` (1-based). Completed runs are skipped, failed ones retried."""
    entry = plan["runs"][index - 1]
    run = entry["run"]
    if entry["status"] != "ok":
        return dict(run=run, status=entry["status"])
    folder = Path(out) / run
    folder.mkdir(parents=True, exist_ok=True)
    if (folder / "_SUCCESS").exists():
        meta = read_json(folder / "meta.json")
        if meta["plan_id"] != plan["plan_id"]:
            raise ValueError(f"{folder} holds a result from another plan")
        return dict(run=run, status="complete", skipped=True)
    (folder / "_FAILED").unlink(missing_ok=True)
    opener = opener or (lambda req: _open(req, timeout=120))
    req = urllib.request.Request(entry["url"], headers={"If-Match": f'"{entry["etag"]}"'})
    started = time.time()
    count = 0
    err_path = folder / "scanner.stderr"
    try:
        with opener(req) as resp, (folder / "hits.tsv.part").open("w") as hits, err_path.open("w") as err:
            served = resp.headers.get("ETag", "").strip('"')
            if served and served != entry["etag"]:
                return _fail(folder, f"object changed: ETag {served} != planned {entry['etag']}")
            dec = subprocess.Popen([zstd, "-dc", "--memory=2048MB"], stdin=subprocess.PIPE,
                                   stdout=subprocess.PIPE, stderr=err)
            scan = subprocess.Popen([str(scanner), plan["context"], plan["variant"]["alt"]],
                                    stdin=dec.stdout, stdout=hits, stderr=err)
            dec.stdout.close()
            try:
                while chunk := resp.read(CHUNK):
                    count += len(chunk)
                    dec.stdin.write(chunk)
            except BrokenPipeError:
                pass
            finally:
                dec.stdin.close()
            codes = dec.wait(), scan.wait()
    except urllib.error.HTTPError as exc:
        reason = "object changed since planning (HTTP 412)" if exc.code == 412 else f"HTTP {exc.code}"
        return _fail(folder, reason)
    except (urllib.error.URLError, OSError, http.client.HTTPException) as exc:
        return _fail(folder, f"transfer: {exc!r}")
    log = err_path.read_text()
    total = re.search(r"unitigs=(\d+)", log)
    if count != entry["bytes"] or codes != (0, 0) or not total:
        return _fail(folder, f"incomplete: streamed {count:,} of {entry['bytes']:,} bytes; "
                             f"zstd/scanner exit {codes}; {log.strip()[-300:]}")
    (folder / "hits.tsv.part").rename(folder / "hits.tsv")
    meta = dict(plan_id=plan["plan_id"], probe_key=plan["probe_key"], run=run, url=entry["url"],
                etag=entry["etag"], last_modified=entry["last_modified"], bytes=entry["bytes"],
                streamed_bytes=count, unitigs=int(total.group(1)), seconds=round(time.time() - started, 1),
                host=os.uname().nodename, finished_utc=now())
    (folder / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    (folder / "_SUCCESS").write_text(meta["finished_utc"] + "\n")
    return dict(run=run, status="complete", seconds=meta["seconds"], bytes=count)


def scan(plan_path, out, units=None, scanner=None, workers=1, budget=DEFAULT_BUDGET,
         receipt=None, opener=None, zstd="zstd"):
    plan = read_json(plan_path)
    authorize(plan, budget, receipt)
    if shutil.which(zstd) is None and not Path(zstd).is_file():
        raise ValueError("zstd is not on PATH")
    Path(out).mkdir(parents=True, exist_ok=True)
    if scanner:
        check_scanner(scanner)
    else:
        scanner = build_scanner(Path(out) / f".scan_unitigs.{os.getpid()}")
    units = units or range(1, len(plan["runs"]) + 1)
    if any(not 1 <= u <= len(plan["runs"]) for u in units):
        raise ValueError(f"units must lie in 1..{len(plan['runs'])}")
    job = lambda u: scan_unit(plan, u, out, scanner, opener, zstd)
    with ThreadPoolExecutor(max(1, workers)) as pool:
        return list(pool.map(job, units))


RANKED = ["rank", "run", "scan_status", "allele_call", "ref_windows", "alt_windows",
          "ref_max_unitig_mean", "alt_max_unitig_mean", "weaker_max_unitig_mean",
          "ref_unitigs", "alt_unitigs", "unitigs_with_both_alleles", "unitigs_scanned",
          "bytes", "etag", "last_modified", "url", "scan_seconds", "finished_utc", "reason"]


def collect(plan_path, scan_dir, out_tsv, hits_dir=None):
    plan = read_json(plan_path)
    check_plan(plan)
    rows = []
    for entry in plan["runs"]:
        run, folder = entry["run"], Path(scan_dir) / entry["run"]
        row = dict(run=run, url=entry["url"], bytes=entry.get("bytes"), etag=entry.get("etag"),
                   last_modified=entry.get("last_modified"))
        if entry["status"] != "ok":
            row["scan_status"] = entry["status"]
        elif (folder / "_SUCCESS").exists():
            meta = read_json(folder / "meta.json")
            if meta["plan_id"] != plan["plan_id"]:
                raise ValueError(f"{folder} belongs to another plan")
            h = parse_hits(folder / "hits.tsv", run)
            n = len(h["ref_offsets"]), len(h["alt_offsets"])
            maxima = [h["ref_max"], h["alt_max"]]
            row.update(
                scan_status="complete",
                allele_call={(1, 1): "both", (1, 0): "ref_only", (0, 1): "alt_only", (0, 0): "no_match"}[
                    (int(n[0] > 0), int(n[1] > 0))],
                ref_windows=n[0], alt_windows=n[1], ref_max_unitig_mean=maxima[0], alt_max_unitig_mean=maxima[1],
                weaker_max_unitig_mean=min(x or 0.0 for x in maxima),
                ref_unitigs="|".join(h["ref_unitigs"]), alt_unitigs="|".join(h["alt_unitigs"]),
                unitigs_with_both_alleles=h["both"], unitigs_scanned=meta["unitigs"],
                scan_seconds=meta["seconds"], finished_utc=meta["finished_utc"],
            )
            if hits_dir:
                Path(hits_dir).mkdir(parents=True, exist_ok=True)
                record = dict(
                    run=run, probe_key=plan["probe_key"], ref_windows=n[0], alt_windows=n[1],
                    method="logan_stream", release_hint=plan["release_hint"],
                    ref_max_unitig_mean=maxima[0], alt_max_unitig_mean=maxima[1],
                    ref_unitigs=h["ref_unitigs"], alt_unitigs=h["alt_unitigs"],
                    object={k: meta[k] for k in ("url", "etag", "last_modified", "bytes")},
                )
                (Path(hits_dir) / f"{run}.hits.json").write_text(json.dumps(record, indent=2) + "\n")
        elif (folder / "_FAILED").exists():
            row.update(scan_status="failed", reason=(folder / "_FAILED").read_text().strip())
        else:
            row["scan_status"] = "incomplete"
        rows.append(row)
    done = [r for r in rows if r["scan_status"] == "complete"]
    done.sort(key=lambda r: (-r["weaker_max_unitig_mean"], -min(r["ref_windows"], r["alt_windows"]),
                             -max(r["ref_max_unitig_mean"] or 0, r["alt_max_unitig_mean"] or 0), r["run"]))
    for i, r in enumerate(done, 1):
        r["rank"] = i
    rest = [r for r in rows if r["scan_status"] != "complete"]
    with Path(out_tsv).open("x") as fh:
        w = csv.DictWriter(fh, RANKED, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(done + rest)
    return done + rest


# --- pure-Python exact matching for small hosted unitig exports ---------------

def window_index(context, alt):
    """Canonical 31-mer -> (allele, offset), dropping windows shared by both alleles."""
    seen = {}
    for allele, seq in (("ref", context), ("alt", context[:30] + alt + context[31:])):
        for i in range(31):
            seen.setdefault(canonical(seq[i : i + 31]), set()).add((allele, i))
    return {w: hits for w, hits in seen.items() if len({a for a, _ in hits}) == 1}


def match_fasta(path, context, alt):
    """Scanner-compatible rows for a small FASTA, e.g. a hosted per-run unitig export."""
    index = window_index(context, alt)
    rows, label, seq = [], None, []

    def emit():
        if label is None:
            return
        s = "".join(seq).upper()
        found = {"ref": set(), "alt": set()}
        for i in range(len(s) - 30):
            for allele, offset in index.get(canonical(s[i : i + 31]), ()):
                found[allele].add(offset)
        if found["ref"] or found["alt"]:
            name, _, note = label.partition(" ")
            rows.append(dict(unitig=name, length=len(s), abundance_annotation=note,
                             ref_windows=",".join(map(str, sorted(found["ref"]))),
                             alt_windows=",".join(map(str, sorted(found["alt"])))))

    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                emit()
                label, seq = line[1:], []
            elif line:
                seq.append(line)
    emit()
    return rows

