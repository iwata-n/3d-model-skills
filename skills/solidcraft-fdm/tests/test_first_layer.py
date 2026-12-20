import csv
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
from pathlib import Path
import sys
import tempfile
import unittest
from zipfile import ZipFile

import shapely as sh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from bambu import read_paths, read_plate
from first_layer import main
from gaps import audit, validate


def project(path):
    # Two instances on different plates. Label 12012 must not be inferred from id 7.
    with ZipFile(path, "w") as z:
        z.writestr("Metadata/project_settings.config", json.dumps({
            "printable_area": ["0x0", "180x0", "180x180", "0x180"],
            "filament_colour": ["#111111", "#ffaa00"],
        }))
        z.writestr("Metadata/model_settings.config", """
        <config><object id="7"><metadata key="name" value="Sample"/></object>
        <plate><metadata key="plater_id" value="2"/><model_instance>
        <metadata key="object_id" value="7"/><metadata key="instance_id" value="1"/>
        <metadata key="identify_id" value="12012"/></model_instance></plate></config>""")
        z.writestr("3D/3dmodel.model", """
        <model xmlns:p="urn:example"><resources><object id="7"><components>
        <component p:path="/3D/sample.model" objectid="10" transform="1 0 0 0 1 0 0 0 1 2 1 0"/>
        </components></object></resources><build><item objectid="7"/>
        <item objectid="7" transform="0 1 0 -1 0 0 0 0 1 230 18 0"/></build></model>""")
        z.writestr("3D/sample.model", """
        <model><resources><object id="10"><mesh><vertices>
        <vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/>
        <vertex x="1" y="3" z="0"/><vertex x="0" y="3" z="0"/>
        </vertices><triangles><triangle v1="0" v2="1" v3="2"/>
        <triangle v1="0" v2="2" v3="3"/></triangles></mesh></object></resources></model>""")


SLICE = """; BambuStudio 02.09.02.65
M83
; CHANGE_LAYER
; OBJECT_ID: 12012
; LINE_WIDTH: 1
; FEATURE: Inner wall
G1 X10.5 Y19
G1 Y22 E1
; FEATURE: Bottom surface
G1 X12.5 Y19
G1 Y22 E1
; stop printing object, unique label id: 12012
G1 X11.5 Y19
G1 Y22 E1
; CHANGE_LAYER
; start printing object, unique label id: 12012
G1 X11.5 Y19
G1 Y22 E1
"""


class TestCheck(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.work = Path(work.name)
        self.file = self.work / "sample.3mf"
        project(self.file)
        self.parts, _ = read_plate(self.file, 2)
        self.paths = read_paths(SLICE.splitlines(), 2)

    def test_placement_and_exact_threshold(self):
        part = self.parts[12012]
        self.assertTrue(part.surface.equals(sh.box(10, 20, 13, 21)))
        validate(self.parts, self.paths, 2)
        result, _, _ = audit(part, self.paths, 2, 1)
        self.assertEqual(result["counts"], {"wall_fill": 1})
        gap = result["gaps"][0]
        self.assertEqual((gap["x_mm"], gap["y_mm"]), (1.5, 0.5))
        self.assertEqual(gap["remaining_mm2"], [1, 0])
        self.assertEqual(audit(part, self.paths, 2, 1.01)[0]["count"], 0)

    def test_colors_and_baseline(self):
        code = SLICE.replace("; FEATURE: Bottom surface", "T1\n; FEATURE: Outer wall")
        paths = read_paths(code.splitlines(), 2)
        old = read_paths(SLICE.replace("12.5", "12.0").splitlines(), 1)
        result, _, _ = audit(self.parts[12012], paths, 2, 0.05, old)
        gap = result["gaps"][0]
        self.assertEqual(gap["kind"], "color_boundary")
        self.assertEqual(gap["slots"], [1, 2])
        self.assertEqual(gap["baseline_overlap_mm2"], 0.5)

    def test_design_holes_and_partial_backing(self):
        part = self.parts[12012]
        part.surface = part.surface - sh.box(11.25, 20.25, 11.75, 20.75)
        code = SLICE.replace("G1 X11.5 Y19", "G1 X11 Y19")
        result, _, _ = audit(part, read_paths(code.splitlines(), 2), 2, 0.05)
        self.assertEqual(result["gaps"][0]["remaining_mm2"], [0.75, 0.375])

    def test_arcs_absolute_e_relative_xy_and_retractions(self):
        code = """M82
M620 S2A
T1000
; CHANGE_LAYER
; OBJECT_ID: 12012
; LINE_WIDTH: 0.42
G92 E30
G1 X1 Y1 E29
G1 E30
G91
G2 X2 I1 J0 E31
G3 X-2 I-1 J0 E32
G1 Y3 E32
"""
        a, b = read_paths(code.splitlines(), 1)[12012, 1]
        self.assertEqual((a.slot, b.width), (3, 0.42))
        self.assertAlmostEqual(a.line.bounds[3], 2, places=3)
        self.assertAlmostEqual(b.line.bounds[3], 2, places=3)
        self.assertEqual(b.line.coords[-1], (1, 1))

    def test_bad_input_cannot_pass_as_zero_gaps(self):
        with self.assertRaisesRegex(ValueError, "LINE_WIDTH"):
            read_paths(SLICE.replace("; LINE_WIDTH: 1", "").splitlines(), 2)
        with self.assertRaisesRegex(ValueError, "layers"):
            read_paths(SLICE.splitlines(), 3)
        with self.assertRaisesRegex(ValueError, "ラベル"):
            validate(self.parts, read_paths(SLICE.replace("12012", "12").splitlines(), 2), 2)
        with self.assertRaisesRegex(ValueError, "外接範囲"):
            validate(self.parts, read_paths(SLICE.replace("12.5", "16.5").splitlines(), 2), 2)

    def test_m1020_selection(self):
        for command in ("M1020 S1 H0", "M1020 S1H0", "M1020 H0 S 1 ; S0"):
            code = SLICE.replace("G1 X12.5", command + "\nG1 X12.5")
            paths = read_paths(code.splitlines(), 2)
            self.assertEqual([p.slot for p in paths[12012, 1]], [1, 2])
        with self.assertRaisesRegex(ValueError, "M1020の材料ID不明"):
            read_paths(("M1020 H0\n" + SLICE).splitlines(), 2)

    def test_m1020_cli_retains_gap_and_reports_missing(self):
        gcode = self.work / "plate_2.gcode"
        out = self.work / "out"
        args = [str(self.file), "--plate", "2", "--layers", "2", "--gcode", str(gcode),
                "--out", str(out), "--fail-on-gaps"]
        for index, cmd in enumerate(("M1020 H0 ; S0", "M1020 S0bad", "M1020 S0.5", "M1020 S2")):
            out = self.work / str(index)
            args[args.index("--out")+1] = str(out)
            gcode.write_text(SLICE.replace("G1 X12.5", cmd + "\nG1 X12.5"), encoding="utf8")
            with self.subTest(cmd=cmd), redirect_stdout(StringIO()), redirect_stderr(StringIO()) as log:
                self.assertEqual(main(args), 2)
                report = json.loads((out / "summary.json").read_text("utf8"))
                self.assertEqual((report["status"], report["total"]), ("unknown", 1))
                reason, = report["missing"]
                self.assertRegex(reason, r"\d+行 M1020の材料ID不明.*S")
                self.assertIn(reason, log.getvalue())
                gap, = report["parts"][0]["gaps"]
                self.assertEqual((gap["area_mm2"], gap["kind"], gap["slots"]), (1, "unknown", [1]))
                self.assertTrue((out / "part-12012.png").is_file())
                self.assertTrue((out / "gaps.csv").is_file())
        with redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            args[args.index("--out")+1] = str(self.work / "strict")
            self.assertEqual(main([*args, "--min-area", "2"]), 2)

    def test_m1020_baseline_cannot_pass(self):
        gcode, old = self.work / "plate_2.gcode", self.work / "old.gcode"
        gcode.write_text(SLICE, encoding="utf8")
        old.write_text("M1020 S-1\n" + SLICE, encoding="utf8")
        args = [str(self.file), "--plate", "2", "--layers", "2", "--gcode", str(gcode),
                "--baseline", str(old), "--out", str(self.work / "comparison")]
        with redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            self.assertEqual(main(args), 2)
        report = json.loads((self.work / "comparison" / "summary.json").read_text("utf8"))
        self.assertIn("baseline: 1行 M1020", report["missing"][0])
        self.assertEqual(report["parts"][0]["gaps"][0]["kind"], "wall_fill")

    def test_cli(self):
        gcode = self.work / "plate_2.gcode"
        gcode.write_text(SLICE, encoding="utf-8")
        out = self.work / "out"
        args = [str(self.file), "--plate", "2", "--layers", "2", "--gcode", str(gcode),
                "--baseline", str(gcode), "--out", str(out), "--fail-on-gaps"]
        with redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            self.assertEqual(main(args), 1)
            summary = json.loads((out / "summary.json").read_text("utf-8"))
            self.assertEqual(summary["total"], 1)
            self.assertTrue((out / "part-12012.png").is_file())
            with (out / "gaps.csv").open(encoding="utf-8-sig") as stream:
                row, = csv.DictReader(stream)
            self.assertEqual(float(row["open_1_to_2_mm2"]), 0)
            self.assertEqual(float(row["baseline_overlap_mm2"]), 1)
            args[args.index("--out")+1] = str(self.work / "strict")
            self.assertEqual(main([*args, "--min-area", "2"]), 0)
            self.assertEqual(main([*args, "--layers", "3"]), 2)


if __name__ == "__main__":
    unittest.main()
