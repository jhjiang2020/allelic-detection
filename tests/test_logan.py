"""Logan plan/scan/collect and the hosted ledger, against a local HTTP stand-in for S3.

Fixture unitigs are cut from the manifest's own verified 61-base context, so no
base is typed by hand. No test touches the network.
"""

import hashlib
import json
import shutil
import subprocess
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from allelic_detection import hosted, logan
from allelic_detection.common import read_json
from allelic_detection.workflow import scan as focal_scan

DATA = Path(__file__).resolve().parents[1] / "examples/cached"
HAVE_TOOLS = shutil.which("zstd") and (shutil.which("c++") or shutil.which("g++"))


class Store(BaseHTTPRequestHandler):
    objects = {}  # path -> bytes
    etags = {}  # path -> served ETag
    truncate = set()  # paths whose body stops halfway

    def log_message(self, *args):
        pass

    def _head(self):
        body = self.objects.get(self.path)
        if body is None:
            self.send_error(404)
            return None
        want = self.headers.get("If-Match")
        if want and want.strip('"') != self.etags[self.path]:
            self.send_error(412)
            return None
        self.send_response(200)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("ETag", f'"{self.etags[self.path]}"')
        self.send_header("Last-Modified", "Sun, 31 Mar 2024 17:04:50 GMT")
        self.end_headers()
        return body

    def do_HEAD(self):
        self._head()

    def do_GET(self):
        body = self._head()
        if body is not None:
            self.wfile.write(body[: len(body) // 2] if self.path in self.truncate else body)


@unittest.skipUnless(HAVE_TOOLS, "needs zstd and a C++ compiler")
class LoganCases(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), Store)
        threading.Thread(target=cls.server.serve_forever, daemon=True).start()
        cls.base = f"http://127.0.0.1:{cls.server.server_port}"
        cls.tmp = TemporaryDirectory()
        cls.scanner = logan.build_scanner(Path(cls.tmp.name) / "scan_unitigs")

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.tmp.cleanup()

    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.data = self.root / "cached"
        shutil.copytree(DATA, self.data)
        self.manifest = self.data / "shortlist.json"
        m, self.context = hosted.focal_query(self.manifest)
        self.variant = m["variant"]
        self.runs = [lib["run"] for lib in m["libraries"]]
        alt = self.context[:30] + self.variant["alt"] + self.context[31:]
        rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        filler = "ACGT" * 20
        # Run 0: accession-prefixed IDs, REF forward and ALT reverse-complemented (km:f: header bug).
        # Run 1: bare numeric IDs, REF only. Run 2: no object.
        self.fastas = {
            self.runs[0]: f">{self.runs[0]}_0 ka:f:2.0\n{filler}\n>{self.runs[0]}_1 ka:f:3.5\n{self.context}\n"
            f">{self.runs[0]}_2 km:f:9.0\n{rc(alt)}\n>{self.runs[0]}_3 ka:f:1.2\n{alt[5:50]}\n",
            self.runs[1]: f">7 ka:f:4.0\n{filler}{self.context}\n>8 ka:f:6.0\n{filler}\n",
        }
        Store.objects.clear(), Store.etags.clear(), Store.truncate.clear()
        for run, text in self.fastas.items():
            body = subprocess.run(["zstd", "-q", "-c"], input=text.encode(), capture_output=True, check=True).stdout
            path = f"/u/{run}/{run}.unitigs.fa.zst"
            Store.objects[path] = body
            Store.etags[path] = hashlib.md5(body).hexdigest()
        patcher = patch.object(logan, "BUCKET_URL", self.base + "/u/{run}/{run}.unitigs.fa.zst")
        patcher.start()
        self.addCleanup(patcher.stop)

    def plan(self, runs=None, name="plan.json"):
        plan = logan.make_plan(self.variant, self.context, runs or self.runs[:3])
        path = self.root / name
        path.write_text(json.dumps(plan))
        return plan, path

    def test_plan_scan_collect_and_resume(self):
        plan, path = self.plan()
        self.assertEqual([e["status"] for e in plan["runs"]], ["ok", "ok", "missing"])
        self.assertEqual(plan["missing"], 1)
        out = self.root / "scan"
        results = logan.scan(path, out, scanner=self.scanner)
        self.assertEqual([r["status"] for r in results], ["complete", "complete", "missing"])
        again = logan.scan(path, out, scanner=self.scanner)
        self.assertTrue(all(r.get("skipped") for r in again[:2]))
        rows = logan.collect(path, out, self.root / "ranked.tsv", self.data)
        by = {r["run"]: r for r in rows}
        first, second = by[self.runs[0]], by[self.runs[1]]
        self.assertEqual((first["allele_call"], first["ref_windows"], first["alt_windows"]), ("both", 31, 31))
        self.assertEqual((first["ref_max_unitig_mean"], first["alt_max_unitig_mean"]), (3.5, 9.0))
        self.assertEqual(first["rank"], 1)
        self.assertEqual(second["allele_call"], "ref_only")
        self.assertEqual(second["ref_unitigs"], f"{self.runs[1]}_7")  # bare ID prefixed once
        self.assertEqual(first["alt_unitigs"], f"{self.runs[0]}_2|{self.runs[0]}_3")  # never doubled
        self.assertEqual(by[self.runs[2]]["scan_status"], "missing")
        # The focal scan reads the new hits JSON, abundance and object identity included.
        rows, _ = focal_scan(self.manifest, self.root / "focal")
        r0 = next(r for r in rows if r["run"] == self.runs[0])
        self.assertEqual((r0["method"], r0["alt_max_unitig_mean"]), ("logan_stream", 9.0))
        self.assertIn("#etag=", r0["kmer_object"])

    def test_incomplete_streams_never_complete(self):
        plan, path = self.plan(self.runs[:2])
        Store.truncate.add(f"/u/{self.runs[0]}/{self.runs[0]}.unitigs.fa.zst")
        Store.etags[f"/u/{self.runs[1]}/{self.runs[1]}.unitigs.fa.zst"] = "changed"
        out = self.root / "scan"
        results = logan.scan(path, out, scanner=self.scanner)
        self.assertEqual([r["status"] for r in results], ["failed", "failed"])
        self.assertIn("412", results[1]["reason"])
        for run in self.runs[:2]:
            self.assertFalse((out / run / "_SUCCESS").exists())
            self.assertFalse((out / run / "hits.tsv").exists())
            self.assertTrue((out / run / "_FAILED").exists())
        # A declared size that disagrees with the bytes served also fails.
        Store.truncate.clear()
        plan["runs"][0]["bytes"] += 7
        plan.pop("plan_id")
        plan["plan_id"] = logan.digest(plan)
        path.write_text(json.dumps(plan))
        self.assertEqual(logan.scan(path, out, [1], scanner=self.scanner)[0]["status"], "failed")
        rows = logan.collect(path, out, self.root / "ranked.tsv")
        self.assertEqual(rows[0]["scan_status"], "failed")

    def test_budget_needs_a_receipt(self):
        plan, path = self.plan(self.runs[:2])
        with self.assertRaisesRegex(ValueError, "budget"):
            logan.scan(path, self.root / "scan", scanner=self.scanner, budget=10)
        receipt = self.root / "receipt.json"
        with self.assertRaisesRegex(ValueError, "not approved"):
            logan.approve(path, receipt, ask=lambda _: "SCAN wrong")
        logan.approve(path, receipt, ask=lambda _: "SCAN " + plan["plan_id"][:16])
        done = logan.scan(path, self.root / "scan", scanner=self.scanner, budget=10, receipt=receipt)
        self.assertEqual([r["status"] for r in done], ["complete", "complete"])
        edited = dict(plan, release_hint="v9")
        path.write_text(json.dumps(edited))
        with self.assertRaisesRegex(ValueError, "edited"):
            logan.scan(path, self.root / "scan2", scanner=self.scanner)

    def test_hosted_ledger_and_queue(self):
        ledger = self.root / "ledger.tsv"
        export = self.root / "export.fa"
        export.write_text(self.fastas[self.runs[0]])
        hosted.record_lookup(self.manifest, ledger, self.runs[0], "ref", "timeout")
        row = hosted.record_lookup(self.manifest, ledger, self.runs[0], "ref", export=export)
        self.assertEqual((row["status"], row["windows"], row["max_unitig_mean"]), ("returned", 31, 3.5))
        with self.assertRaisesRegex(ValueError, "already recorded"):
            hosted.record_lookup(self.manifest, ledger, self.runs[0], "ref", "timeout")
        hosted.record_lookup(self.manifest, ledger, self.runs[0], "alt", export=export)
        hosted.record_lookup(self.manifest, ledger, self.runs[1], "alt", "timeout")
        unresolved = hosted.unresolved_runs(self.manifest, ledger)
        self.assertNotIn(self.runs[0], unresolved)
        self.assertIn(self.runs[1], unresolved)
        m = read_json(self.manifest)
        m["libraries"][1]["first_public"] = "2024-06-30"
        self.manifest.write_text(json.dumps(m))
        rows, local = hosted.make_queue(self.manifest, self.root / "queue.tsv", ledger)
        self.assertEqual(local, [self.runs[1]])
        self.assertNotIn(self.runs[0], {r["run"] for r in rows})
        text = (self.root / "queue.tsv").read_text()
        self.assertIn("# max_in_flight=1", text)


if __name__ == "__main__":
    unittest.main()
