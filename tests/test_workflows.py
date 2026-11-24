"""Offline regression cases. All biological expectations come from the prior analyses."""

import csv
import gzip
import hashlib
import io
import json
import shutil
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from allelic_detection import acquisition, hosted
from allelic_detection.cli import main
from allelic_detection.common import read_json
from allelic_detection.discovery import discover
from allelic_detection.workflow import scan

DATA = Path(__file__).resolve().parents[1] / "examples/cached"


class Cases(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.data = self.root / "cached"
        shutil.copytree(DATA, self.data)

    def edit(self, filename, change):
        path = self.data / filename
        m = read_json(path)
        change(m)
        path.write_text(json.dumps(m))
        return path

    def test_all_focal_assays(self):
        expected = read_json(self.data / "expected-counts.json")
        for case in ("atac", "rna-focal", "chip-rs6518598", "chip-rs2531711"):
            rows, plan = scan(self.data / (case + ".json"), self.root / case)
            self.assertFalse(plan["runs"])
            for r in rows:
                key = r["run"] + "/" + case[5:] if case.startswith("chip") else r["run"]
                self.assertEqual([r["ref_n"], r["alt_n"]], expected[key])
                self.assertEqual(r["transferred_bytes"], 0)
                self.assertNotIn("nominal_p", r)
                if not r["depth"]:
                    self.assertIsNone(r["alt_fraction"])

    def test_range_protocol(self):
        path = self.data / "atac.json"
        m = read_json(path)
        index = {}
        for lib in m["libraries"]:
            for name in ("path", "index"):
                filename = lib["alignment"][name]
                url = "https://cache.invalid/" + filename
                index[url] = (self.data / filename).read_bytes()
                lib["alignment"][name] = url
        path.write_text(json.dumps(m))

        class Response(io.BytesIO):
            status = 206

        def ranges(req, **kwargs):
            data = index[req.full_url]
            lo, hi = map(int, req.get_header("Range")[6:].split("-"))
            hi = min(len(data) - 1, hi)
            res = Response(data[lo : hi + 1])
            res.headers = {"Content-Range": f"bytes {lo}-{hi}/{len(data)}"}
            return res

        with patch("urllib.request.urlopen", ranges):
            rows, _ = scan(path, self.root / "range")
            self.assertEqual([r["alt_n"] for r in rows], [7, 12])
            self.assertTrue(all(r["transport"] == "https_bam_bai_range" for r in rows))
            rows, _ = scan(path, self.root / "budget", budget=2)
            self.assertTrue(
                all(
                    r["transferred_bytes"] == 1
                    and r["status"] == "regional_input_unavailable"
                    for r in rows
                )
            )

        class NoRange(io.BytesIO):
            status = 200
            headers = {}

            def read(self, *args):
                raise AssertionError("read a full-object response")

        with patch("urllib.request.urlopen", side_effect=lambda *a, **k: NoRange()):
            rows, _ = scan(path, self.root / "no-range")
            self.assertTrue(
                all(
                    r["status"] == "regional_input_unavailable"
                    and r["transferred_bytes"] == 0
                    for r in rows
                )
            )

    def test_shortlist_and_local_scanner(self):
        with patch(
            "urllib.request.urlopen",
            side_effect=AssertionError("unexpected network access"),
        ):
            rows, plan = scan(self.data / "shortlist.json", self.root / "screen")
            self.assertEqual(
                [r["status"] for r in rows],
                ["kmer_hit", "kmer_hit", "kmer_no_hit", "kmer_unavailable"],
            )
            self.assertEqual(
                [(rows[i]["ref_windows"], rows[i]["alt_windows"]) for i in range(3)],
                [(9, 31), (31, 0), (0, 0)],
            )
            self.assertEqual(plan["known_bytes"], 27314293730)
            self.assertEqual(
                [r["run"] for r in plan["runs"]], ["SRR16865983", "SRR16865984"]
            )
            path = self.edit(
                "shortlist.json",
                lambda m: m["libraries"][0].update(
                    kmer={"unitigs": "probe-controls.fa"}
                ),
            )
            rows, _ = scan(path, self.root / "controls")
            self.assertEqual((rows[0]["ref_windows"], rows[0]["alt_windows"]), (31, 31))
            self.assertNotIn("depth", rows[0])

    def test_failed_alignment_and_scope(self):
        def edit(m):
            for lib in m["libraries"]:
                lib["alignment"] = {
                    "assembly": "hg38",
                    "path": "missing.bam",
                    "index": "missing.bam.bai",
                }

        path = self.edit("shortlist.json", edit)
        rows, plan = scan(path, self.root / "fallback")
        self.assertEqual(len(plan["runs"]), 2)
        self.assertTrue(all("regional access" in r["reason"] for r in rows))

        def alter(m):
            v = m["variant"]
            v["alt"] = next(x for x in "ACGT" if x not in (v["ref"], v["alt"]))

        path = self.edit("shortlist.json", alter)
        rows, plan = scan(path, self.root / "changed")
        self.assertFalse(plan["runs"])
        self.assertEqual(rows[0]["status"], "kmer_unavailable")

    def test_native_reference_checks(self):
        path = self.edit(
            "atac.json",
            lambda m: m["libraries"][0]["alignment"].update(assembly="hg19"),
        )
        rows, _ = scan(path, self.root / "wrong")
        self.assertEqual(rows[0]["status"], "regional_input_unavailable")
        path = self.edit(
            "atac.json",
            lambda m: m["variant"].update(
                ref=m["variant"]["alt"], alt=m["variant"]["ref"]
            ),
        )
        with self.assertRaisesRegex(ValueError, "reference base"):
            scan(path, self.root / "wrong-base")

    def test_hosted_exports(self):
        path = self.data / "shortlist.json"
        probes = self.root / "probes"
        hosted.export_queries(path, probes)
        self.assertTrue((probes / "ref.fa").is_file() and (probes / "alt.fa").is_file())
        ref = self.root / "ref.csv"
        alt = self.root / "alt.csv"
        ref.write_text("acc,kmer_coverage\nSRR28353745,0.6\n")
        alt.write_text("acc,kmer_coverage\n")
        hosted.import_exports(
            path, probes / "query.json", ref, alt, self.data / "hosted.json"
        )
        self.edit("shortlist.json", lambda m: m.update(hosted_hits="hosted.json"))
        rows, plan = scan(path, self.root / "import")
        self.assertEqual(rows[-1]["status"], "kmer_hit")
        self.assertEqual(len(plan["runs"]), 3)

    def test_arm_routing_and_report(self):
        path = self.edit(
            "rna-arms.json",
            lambda m: m["libraries"][0].update(kmer={"unitigs": "must-never-open"}),
        )
        with patch(
            "allelic_detection.workflow.evidence",
            side_effect=AssertionError("arm requested a k-mer"),
        ):
            rows, plan = scan(path, self.root / "arm-plan")
        self.assertEqual(rows[0]["status"], "arm_raw_candidate")
        self.assertEqual(plan["known_bytes"], 676963734)
        with self.assertRaisesRegex(ValueError, "focal"):
            hosted.export_queries(path, self.root / "wrong")
        out = self.root / "arms"
        main(
            [
                "arm-report",
                "--counts",
                str(self.data / "rna-counts.tsv.gz"),
                "--arms",
                str(self.data / "arms.tsv"),
                "--mode",
                "rna-split",
                "--baseline",
                "chr2",
                "--out",
                str(out),
            ]
        )
        self.assertEqual(
            (out / "arms.tsv").read_bytes(),
            (self.data / "expected-arms.tsv").read_bytes(),
        )
        with gzip.open(self.data / "rna-counts.tsv.gz", "rt") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(rows), 38387)
            self.assertTrue(all(r["dna_het"] == "." for r in rows))

    def test_discovery(self):
        for series, project, assay, n in [
            ("GSE188422", "PRJNA778764", "ATAC", 35),
            ("GSE30399", "SRP007418", "ChIP", 11),
        ]:
            m = discover(
                series,
                assay,
                {"mode": "arms"},
                self.data / (project + ".ena.tsv"),
                self.data / (series + ".soft.gz"),
            )
            self.assertEqual(len(m["libraries"]), n)
            self.assertTrue(all(r["gsm"] and r["raw"] for r in m["libraries"]))

    def test_approval_requires_complete_transfer_estimate(self):
        def omit_size(m):
            m["libraries"][0]["raw"][0]["bytes"] = None

        path = self.edit("shortlist.json", omit_size)
        _, plan = scan(path, self.root / "unknown")
        self.assertEqual(plan["unknown_files"], 1)
        with self.assertRaisesRegex(ValueError, "file sizes"):
            acquisition.check_plan(plan)

    def test_approval_blocks_both_real_plans_before_raw_io(self):
        cfg = self.root / "config"
        cfg.write_text("{}")
        adapter = Path(__file__).resolve().parents[1] / "adapters/bulk-align"
        for case in ("shortlist", "rna-arms"):
            out = self.root / case
            scan(self.data / (case + ".json"), out)
            plan = out / "raw-plan.json"
            receipt = out / "receipt"
            with (
                patch(
                    "allelic_detection.acquisition.source_file",
                    side_effect=AssertionError("opened reads"),
                ),
                patch("subprocess.run", side_effect=AssertionError("launched aligner")),
            ):
                with self.assertRaises(FileNotFoundError):
                    acquisition.align(plan, adapter, cfg, receipt, out / "align")
                with self.assertRaisesRegex(ValueError, "not approved"):
                    acquisition.approve(plan, adapter, cfg, receipt, ask=lambda _: "no")
                self.assertFalse(receipt.exists())
                receipt.write_text("{}")
                with self.assertRaisesRegex(ValueError, "approval"):
                    acquisition.align(plan, adapter, cfg, receipt, out / "align")

    def test_approved_dispatch_with_dummy_inputs_and_adapter(self):
        # Exercise the executable boundary. The fixture adapter emits a pre-existing small BAM.
        data = gzip.compress(b"")
        raw = self.data / "empty.fastq.gz"
        raw.write_bytes(data)

        def change(m):
            m["libraries"][0]["raw"] = [
                dict(local=raw.name, bytes=len(data), md5=hashlib.md5(data).hexdigest())
            ]

        path = self.edit("rna-arms.json", change)
        out = self.root / "plan"
        _, p = scan(path, out)
        self.assertEqual((p["known_bytes"], p["cached_bytes"]), (0, len(data)))
        plan = out / "raw-plan.json"
        receipt = out / "receipt.json"
        cfg = self.root / "config.json"
        settings = json.dumps(
            {
                "fixture": str(self.data / "SRR20824723.bam"),
                "md5": hashlib.md5(data).hexdigest(),
            }
        )
        cfg.write_text(settings)
        adapter = self.root / "adapter"
        import sys

        adapter.write_text(
            "#!"
            + sys.executable
            + "\n"
            + """
import hashlib, json, shutil, sys
from pathlib import Path
job=json.loads(Path(sys.argv[-1]).read_text())
config=json.loads(Path(job['config']).read_text())
if sys.argv[1]=='--check':
    assert 'reads' not in job and Path(config['fixture']).is_file()
else:
    assert hashlib.md5(Path(job['reads'][0]).read_bytes()).hexdigest()==config['md5']
    shutil.copyfile(config['fixture'],job['out_bam'])
    shutil.copyfile(config['fixture']+'.bai',job['out_bam']+'.bai')
"""
        )
        adapter.chmod(0o755)

        def confirm(prompt):
            return prompt.split("Type ", 1)[1].split(" to approve", 1)[0]

        acquisition.approve(plan, adapter, cfg, receipt, ask=confirm)
        acquisition.align(plan, adapter, cfg, receipt, self.root / "aligned")
        self.assertTrue((self.root / "aligned/SRR20824723/aligned.bam.bai").exists())
        with patch(
            "allelic_detection.acquisition.source_file",
            side_effect=AssertionError("opened reads"),
        ):
            cfg.write_text('{"threads":4}')
            with self.assertRaisesRegex(ValueError, "approval"):
                acquisition.align(
                    plan, adapter, cfg, receipt, self.root / "changed-cfg"
                )
            cfg.write_text(settings)
            new = self.edit("rna-arms.json", lambda m: m.update(chromosomes=["chr2"]))
            scan(new, self.root / "changed-plan")
            with self.assertRaisesRegex(ValueError, "approval"):
                acquisition.align(
                    self.root / "changed-plan/raw-plan.json",
                    adapter,
                    cfg,
                    receipt,
                    self.root / "stale",
                )
        with self.assertRaisesRegex(ValueError, "already used"):
            acquisition.align(plan, adapter, cfg, receipt, self.root / "repeat")
        receipt = out / "retry-receipt.json"
        acquisition.approve(plan, adapter, cfg, receipt, ask=confirm)
        raw.write_bytes(b"x" * len(data))
        with self.assertRaisesRegex(ValueError, "MD5"):
            acquisition.align(plan, adapter, cfg, receipt, self.root / "corrupt")
        self.assertFalse((self.root / "corrupt").exists())
