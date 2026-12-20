"""Run public entry points in a separate working directory."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SKILL = Path(__file__).resolve().parents[1]
SPEC = SKILL / "examples" / "conditions.json"
ALL = ",".join(f"{n:02d}" for n in range(1, 13))


class PublicCLI(unittest.TestCase):
    def setUp(self):
        sandbox = tempfile.TemporaryDirectory()
        self.addCleanup(sandbox.cleanup)
        self.work = Path(sandbox.name)
        self.invoke(0, "sample_plate", "fixture")

    def invoke(self, status, script, *args):
        completed = subprocess.run(
            [sys.executable, "-X", "utf8", "-B", SKILL / "scripts" / (script+".py"), *args],
            cwd=self.work, capture_output=True, encoding="utf8")
        self.assertEqual(completed.returncode, status, completed.stdout + completed.stderr)
        return completed

    def read(self, path):
        return json.loads((self.work / path).read_text(encoding="utf8"))

    def test_every_check(self):
        self.invoke(1, "audit", "--plate", "1", "--out", "run", "--checks", ALL, "--spec", SPEC,
                    "--project", "fixture/sample.3mf", "--gcode", "fixture/paths.txt",
                    "--result", "fixture/result.json")
        report = self.read("run/audit.json")
        rows = report["checks"]
        self.assertEqual(list(rows), ALL.split(","))
        self.assertEqual(report["files"]["spec"]["sha256"], hashlib.sha256(SPEC.read_bytes()).hexdigest())
        self.assertEqual([n for n, v in rows.items() if v["status"] == "review"],
                         ["02", "03", "08", "09", "10", "11"])
        self.assertEqual(rows["12"]["status"], "not_applicable")
        self.assertIsNone(rows["12"]["count"])
        self.assertTrue((self.work / "run/first-layer/part-77.png").is_file())

    def test_measurement_only_and_output_protection(self):
        args = ["--spec", SPEC, "--plate", "1", "--checks", "05,06,07", "--out", "measure"]
        self.invoke(0, "audit", *args)
        report = self.read("measure/audit.json")
        self.assertEqual(list(report["files"]), ["spec"])
        self.assertTrue(all(x["status"] == "checked" for x in report["checks"].values()))
        self.invoke(2, "audit", *args)
        self.assertEqual(self.read("measure/audit.json"), report)

    def test_known_findings_with_missing_measurements(self):
        self.invoke(2, "audit", "--spec", SKILL/"examples"/"incomplete.json", "--plate", "1",
                    "--checks", "05,06,07", "--out", "partial")
        rows = self.read("partial/audit.json")["checks"]
        for row in rows.values():
            self.assertEqual((row["status"], row["count"]), ("unknown", None))
            self.assertTrue(row["missing"])
        self.assertIn("亀裂", rows["06"]["findings"])
        self.assertIn("反り許容超過", rows["07"]["findings"])

    def test_no_evidence(self):
        self.invoke(2, "audit", "--plate", "1", "--checks", ALL, "--out", "empty")
        rows = self.read("empty/audit.json")["checks"]
        self.assertEqual(len(rows), 12)
        for row in rows.values():
            self.assertEqual((row["status"], row["count"]), ("unknown", None))
            self.assertTrue(row["missing"])

    def test_plate_set(self):
        args = ["fixture/result.json", "--expect-plates", "1"]
        result = self.invoke(0, "slice_report", *args)
        self.assertEqual(json.loads(result.stdout)["estimated_total_seconds"], 10)
        self.invoke(1, "slice_report", *args, "2")

    def test_first_layer_missing_header(self):
        data = (self.work / "fixture/paths.txt").read_text(encoding="utf8")
        (self.work / "broken.txt").write_text(data.split("\n", 1)[1], encoding="utf8")
        self.invoke(2, "first_layer", "fixture/sample.3mf", "--gcode", "broken.txt", "--layers", "2",
                    "--fail-on-gaps", "--out", "gaps")
        summary = self.read("gaps/summary.json")
        self.assertEqual((summary["status"], summary["total"]), ("unknown", 1))
        self.assertTrue(summary["missing"])

    def test_bundled_wallcheck(self):
        result = self.invoke(1, "wallcheck", "fixture/sample.3mf", "--min-wall", "1.2",
                             "--min-height", "0", "--json", "-")
        info = json.loads(result.stdout)
        self.assertEqual((info["findings"], info["errors"]), (1, 0))
