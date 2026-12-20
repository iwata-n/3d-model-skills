"""Offline review regressions. All paths here are parser input only."""
from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import audit
from sample_plate import Sample
from bambu import read_paths
import geometry
import metrics
from paths import parse
from slice_report import VERIFIED_STUDIO_VERSIONS, summarize
from test_audit import END, HEADER, job, move, path

REC = dict(good=2, tower_g=1, ejected_g=3, support_g=0, brim_g=0, rejects_g=0,
           other_g=0, quality_ok=True, total_error_g=.1, seconds=120)


class Evidence(unittest.TestCase):
    def test_crack_without_permanent_set(self):
        r = metrics.load_test(dict(cracked=True, direction="Z", load_N=1, required_N=1,
                                   cycles=3, required_cycles=3, max_set_mm=1))
        self.assertIsNone(r["count"])
        self.assertIn("亀裂", r["findings"])
        self.assertIn("set_mm", str(r["missing"]))

    def test_missing_and_duplicate_locations_keep_high_sample(self):
        for spec in [dict(lift_mm=[.3]), dict(lift_mm=[.3, 0, 0, None]),
                     dict(lift_mm=[.3, 0, 0, 0], positions=["左前", "左前", "右奥", "左奥"])]:
            r = metrics.adhesion(dict(spec, max_lift_mm=.2), {})
            self.assertEqual((r["status"], r["count"], r["data"]["max_lift_mm"]), ("unknown", None, .3))
            self.assertTrue(r["findings"])
        r = metrics.adhesion(dict(lift_mm=[0, .2], positions=["A", "B"],
                                  required_positions=["B", "A"], max_lift_mm=.2), {})
        self.assertEqual(r["count"], 0)

    def test_quality_failure_and_incomplete_weighing(self):
        j = job(move(), move(slot=2))
        j.settings.update(filament_ids="A;A", filament_type="PLA;PLA")
        bad = dict(REC, quality_ok=False, ejected_g=2)
        for run in (bad, dict(bad, good=0), {k:v for k, v in bad.items() if k != "other_g"}):
            r = metrics.waste(j, dict(same_material=True, comparable=True, before=REC, after=run))
            self.assertEqual(r["data"]["pairs"], [dict(nozzle=0, old=1, new=2, count=1)])
            self.assertIn("after 品質不合格", r["findings"])
            self.assertIsNone(r["data"]["saved_g_per_good"])
            if run is bad:
                self.assertEqual(r["status"], "review")
                self.assertEqual(r["data"]["reference_difference_g_per_good"], .5)
            else:
                self.assertIsNone(r["count"])
                self.assertEqual(r["data"]["before"]["recovered_g_per_good"], 2)

    def test_clock_per_layer_and_material(self):
        j = job(move(), move(layer=2))
        j.settings.update(filament_max_volumetric_speed=".01", filament_diameter="2",
                          slow_down_for_layer_cooling="1", slow_down_layer_time="4,")
        for times in ({"1":3}, {"1":3, "2":None}):
            r = metrics.flow(j, dict(layer_seconds=times))
            self.assertEqual(len(r["findings"]), 3)
            self.assertIsNone(r["count"])
            self.assertEqual(r["data"]["short_layers"][0]["layer"], 1)
            self.assertIn(1, r["data"]["peaks"])


class Commands(unittest.TestCase):
    def test_tool_contradictions_both_directions(self):
        for nn, h in [(1, 0), (0, 1)]:
            for kind in ("M1020 S1", "T1"):
                j = path(f"T0\nG1 X2 E1\n; NOZZLE_CHANGE_START OF0 NF1 ON0 NN{nn}\n"
                         f"{kind} H{h}\n; NOZZLE_CHANGE_END OF0 NF1 ON0 NN{nn}\nG1 X3 E1")
                data, _ = metrics.selections(j)
                self.assertIn("tool", j.problems)
                self.assertIsNone(data["tool_changes"])
                self.assertIsNone(data["same_nozzle_changes"])
                self.assertIsNone(data["runs"][1]["nozzle"])
                self.assertEqual(metrics.waste(j, {})["status"], "unknown")

    def test_invalid_m1020_resets_both_readers_until_next_selection(self):
        for args in ("", "H0", "S", "Sbad", "S0bad", "S-1", "S0.5", "S255", "S9999",
                     "S3", "S1 S0", "S0 S", "H0 ; S0"):
            with self.subTest(args=args):
                code = f"T0\nG1 X2 E1\nM1020 {args}\nG1 X3 E1\nM1020 S1 H1\nG1 X4 E1"
                lines = (HEADER + code + END).splitlines()
                job = parse(lines)
                missing = []
                paths = read_paths(lines, 1, missing=missing)[77, 1]
                self.assertEqual([p.slot for p in paths], [1, None, 2])
                self.assertEqual([m.slot for m in job.moves()], [1, None, 2])
                reason, = missing
                self.assertIn("M1020の材料ID不明", reason)
                self.assertIn(reason, job.problems["tool"])
                counts, _ = metrics.selections(job)
                for key in ("material_changes", "tool_changes", "same_nozzle_changes"):
                    self.assertIsNone(counts[key])

    def test_tool_limits_without_hardware_or_map_disagreement(self):
        for limit, tool in [(1, 1), (3, 3), (3, 99)]:
            header = HEADER.replace("0,1,0", str(tool)).replace("M83", f"; extruder_nozzle_count = {limit}\nM83")
            j = parse((header + f"M1020 S0 H{tool}\nG1 X2 E1" + END).splitlines())
            self.assertIsNone(metrics.selections(j)[0]["same_nozzle_changes"])
        for cmd in ["M620 S1A\nT0", "; NOZZLE_CHANGE_START OF0 NF1 ON0 NN1\n"
                    "; NOZZLE_CHANGE_END OF0 NF1 ON0 NN1\nT2"]:
            self.assertIn("tool", path(f"T0\nG1 X2 E1\n{cmd}\nG1 X3 E1").problems)

    def test_own_tool_recovery(self):
        for select in ("", "T0", "T1\nG1 X4 E1\nT0"):
            code = f"T0\nG1 X2 E1\nG1 E-.8\n{select}\nG1 X8 E.8\nG1 X9 E1"
            j = path(code)
            paths = read_paths((HEADER+code+END).splitlines(), 1)[77, 1]
            self.assertEqual([m.line for m in j.moves()], [m.line for m in paths])
            self.assertEqual([m.line.length for m in paths if m.slot == 1], [1, 1])
            tower = path(code.replace("G1 E-.8", "; FEATURE: Prime tower\nG1 E-.8"))
            self.assertEqual(metrics.selections(tower)[1][1], 1.)

    def test_absolute_relative_z_reset_and_travel_hop(self):
        for travel in ("G1 Z999\nG1 Z.2", "G91\nG1 Z3\nG1 Z-3", "G92 Z5\nG1 Z5"):
            self.assertFalse(path(f"T0\n{travel}\nG1 X2 E1").problems)
        for drift in ("G1 Z999", "G91\nG1 Z.1", "G92 Z0\nG1 Z.2"):
            self.assertIn("geometry", path(f"T0\n{drift}\nG1 X2 E1").problems)

    def test_duplicate_roles_seam_and_bridge(self):
        for marker in ["; FEATURE: Outer wall", "; OBJECT_ID: 77"]:
            j = path(f"T0\nG1 X5 E.5\n{marker}\nG1 X9 E.5")
            self.assertEqual(len(geometry.finishes(j, {})["data"]["outer_starts"]), 1)
            self.assertEqual(len(list(geometry.runs(j.layers[1]))), 1)
        self.assertEqual(len(list(geometry.runs(path("T0\nG1 X5 E.5\nG4 P100\nG1 X9 E.5").layers[1]))), 2)



class PlateAudit(unittest.TestCase, Sample):
    """A two-layer rectangular bar, built entirely in a temporary directory."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        Sample.__init__(self, self.work)
        self.color = dict(label=77, materials=[1], layers=[1], min_fraction=.99)
        self.point = dict(label=77, xy=[5, 1], surface_z=0, direction="up", min_mm=.4)
        self.spec = {"02":dict(layers=1), "03":dict(max_span_mm=3),
                     "08":[self.color], "09":[self.point]}

    def check_plate(self, checks, expected, *, code=None, plate=1):
        out = self.work/str(len(list(self.work.iterdir())))
        args = ["--plate", str(plate), "--checks", checks, "--project", str(self.project),
                "--out", str(out)]
        for k, text in [("gcode", code or self.code), ("result", json.dumps(self.doc)),
                        ("spec", json.dumps(self.spec))]:
            file = self.work/(k + (".gcode" if k == "gcode" else ".json"))
            file.write_text(text, encoding="utf8")
            args += ["--"+k, str(file)]
        with redirect_stdout(StringIO()) as log, redirect_stderr(log):
            rc = audit.main(args)
        self.assertEqual(rc, expected, log.getvalue())
        results = audit.read_json(out/"audit.json")["checks"]
        for row in results.values():
            if row["status"] == "unknown":
                self.assertIsNone(row["count"])
                self.assertTrue(row["missing"])
        return results

    def test_real_gap_cli_and_collinear_bridge(self):
        control = self.check_plate("02,03", 1)
        code = self.code.replace("G1 X8", "G1 E-.8\nG1 X8 E.8").replace(
            "G1 X9 E.5", "; FEATURE: Bridge\nG1 X9 E.5")
        r = self.check_plate("02,03", 1, code=code)
        self.assertEqual(r["02"]["findings"], control["02"]["findings"])
        self.assertEqual(r["02"]["count"], 1)
        self.assertAlmostEqual(r["02"]["findings"][0]["area_mm2"], 5.21586, places=5)
        self.assertEqual(r["03"]["data"]["max_by_kind_mm"], {"bridge":5})
        self.assertEqual(r["03"]["count"], 1)
        self.check_plate("02", 2, code=self.code.replace("G1 X2", "G1 E-.05\nG1 X2"))

    def test_m1020_partial_cli_results_survive_integration(self):
        self.spec["04"] = dict(required_materials=[1, 2])
        for cmd in ("M1020 H0", "M1020 S0.5", "M1020 S255", "M1020 S1"):
            with self.subTest(cmd=cmd):
                code = self.code.replace("G1 X8", cmd + "\nG1 X8")
                r = self.check_plate("01,02,03,04,08,09,10,11,12", 2, code=code)
                for check in r.values():
                    self.assertEqual(check["status"], "unknown")
                    self.assertIn("M1020の材料ID不明", str(check["missing"]))
                self.assertAlmostEqual(r["02"]["findings"][0]["area_mm2"], 5.21586, places=5)
                self.assertEqual(r["02"]["data"]["total"], 1)
                self.assertNotIn("経路不一致", str(r["02"]["missing"]))
                self.assertEqual(r["03"]["data"]["max_by_kind_mm"], {"bridge":5})
                self.assertEqual(r["04"]["data"]["total_g"], .01)
                self.assertIsNone(r["04"]["data"]["same_nozzle_changes"])
                self.assertEqual(r["04"]["findings"], ["指定した材料2の使用量なし"])

    def test_studio_version_required_for_paths_and_exchange_definition(self):
        self.assertEqual(VERIFIED_STUDIO_VERSIONS, {"02.09.02.65"})
        self.doc["sliced_plates"][0]["filament_change_times"] = 1
        known = self.check_plate("04", 1)["04"]
        self.assertIn("Studio交換欄に差", str(known["findings"]))
        for header in ("; BambuStudio 02.09.02.66", "; BambuStudio 02.09.02.650", ""):
            with self.subTest(header=header):
                code = self.code.replace("; BambuStudio 02.09.02.65", header)
                r = self.check_plate("01,02,03,04,08,09,10,11,12", 2, code=code)
                for check in r.values():
                    self.assertEqual(check["status"], "unknown")
                    self.assertIn("未検証のStudio版", str(check["missing"]))
                self.assertIn("交換欄の定義未確認", str(r["04"]["missing"]))
                self.assertFalse(r["04"]["findings"])
                self.assertEqual(r["04"]["data"]["studio_filament_change_times"], 1)
                self.assertEqual(r["04"]["data"]["total_g"], .01)
                self.assertEqual(len(r["02"]["findings"]), 1)

    def test_z_and_stale_layer(self):
        r = self.check_plate("01,03,04,09", 2, code=self.code.replace("Z.4", "Z181"))
        self.assertEqual(r["01"]["findings"][0]["command_z_mm"], 181)
        self.assertTrue(all(t["status"] == "unknown" for t in r.values()))
        for drop in ["; FEATURE: Bridge\n", "; FEATURE: Bridge\n; LINE_WIDTH: 1\n",
                     "; LINE_WIDTH: 1\nG1 X5"]:
            code = self.code.replace(drop, "G1 X5" if drop.endswith("X5") else "")
            r = self.check_plate("09", 2, code=code)
            self.assertIn("継承", str(r["09"]["missing"]))
        self.spec["02"]["layers"] = 2
        r = self.check_plate("02", 2, code=self.code.replace("; FEATURE: Bridge\n", ""))
        self.assertIn("経路不一致", str(r["02"]["missing"]))
        self.assertEqual(len(r["02"]["findings"]), 1)

    def test_json_and_diameter_mismatch(self):
        self.check_plate("04,12", 0)
        for k, v in [("wall_loops", 10), ("plate_index", 2), ("layer_height", .12),
                     ("sparse_infill_density", 24)]:
            old = self.doc[k]
            self.doc[k] = v
            r = self.check_plate("04,12", 2)
            self.assertIn(k, str(r["04"]["missing"]))
            self.doc[k] = old
        self.check_plate("04,12", 2, code=self.code.replace("nozzle_diameter = 0.4", "nozzle_diameter = 0.6"))

    def test_tool_and_density_without_hardware(self):
        r = self.check_plate("04,12", 2, code=self.code.replace("T0", "M1020 S0 H99"))
        self.assertIsNone(r["04"]["data"]["same_nozzle_changes"])
        self.assertEqual(r["12"]["status"], "unknown")
        self.spec["04"] = {"required_materials":[2]}
        r = self.check_plate("04", 2, code=self.code.replace("1.24", "1.24,"))
        self.assertEqual(len(r["04"]["findings"]), 2)
        self.assertEqual(r["04"]["data"]["total_g"], .01)

    def test_duplicate_and_part_material(self):
        self.make_project(ids=(1, 1))
        r = self.check_plate("04", 2)
        self.assertIn("plater_id", str(r["04"]["missing"]))
        self.make_project(slot=2)
        self.color["materials"] = [2]
        r = self.check_plate("04,08", 2)
        self.assertIn("指定材料", str(r["04"]["missing"]))
        self.assertFalse(r["08"]["findings"][0]["center"])

    def test_unresolved_material_override(self):
        r = self.check_plate("04", 2, code=self.code.replace("G90", "; wall_filament = 2\nG90"))
        self.assertIn("上書き", str(r["04"]["missing"]))
        self.config["wall_filament"] = "2"
        self.make_project()
        self.check_plate("04", 2)

    def test_selected_plate_survives_missing_other_mass(self):
        self.make_project(ids=(1, 2))
        first, = self.doc["sliced_plates"]
        self.doc["sliced_plates"] = [dict(first, filaments=[dict(id=1)]), dict(first, id=2)]
        with self.assertRaises(KeyError):
            summarize(self.doc, [1, 2])
        r = self.check_plate("04", 2, plate=2)["04"]
        self.assertEqual(r["data"]["total_g"], .01)
        self.assertEqual(r["data"]["tool_changes"], 0)
        self.assertIn("プレート1", str(r["missing"]))
        self.doc["sliced_plates"] = [dict(first, id=2)]
        self.check_plate("04", 2, plate=2)
        self.doc["plate_index"] = 2
        self.check_plate("04", 0, plate=2)

    def test_missing_selected_mass_preserves_independent_values(self):
        self.doc["sliced_plates"][0]["filaments"][0].pop("total_used_g")
        self.spec["04"] = dict(required_materials=[1, 2])
        r = self.check_plate("04", 2)["04"]
        self.assertIsNone(r["data"]["total_g"])
        self.assertEqual(r["data"]["material_changes"], 0)
        self.assertEqual(r["data"]["estimated_total_seconds"], 10)
        self.assertIn("材料2", str(r["findings"]))
        self.assertNotIn("材料1", str(r["findings"]))

    def test_layer_point_and_partial_failures(self):
        self.color["layers"] = [1, 3]
        self.spec["09"] += [dict(self.point, direction="?"), dict(self.point, xy=[100, 100]),
                            dict(self.point, surface_z=.5), dict(self.point, unknown=1, xy=[201, 201])]
        r = self.check_plate("08,09", 2)
        for key in ("08", "09"):
            self.assertEqual(r[key]["status"], "unknown")
            self.assertEqual(len(r[key]["findings"]), 1)
            self.assertEqual(len(r[key]["data"]), 1)
        self.assertEqual(r["09"]["data"][0]["solid_mm"], 0)

    def test_opening_and_boundary(self):
        self.color["min_fraction"] = 0
        self.color["openings"] = [[[x, y], [x+.1, y], [x+.1, y+.1], [x, y+.1]]
                                  for x, y in [(5, 1), (100, 100), (201, 201)]]
        r = self.check_plate("08", 2, code=self.code.replace("Y1 Z.2", "Y.5 Z.2"))["08"]
        self.assertEqual(len(r["data"]), 2)
        self.assertEqual(r["data"][1]["blocked_fraction"], 0)
        self.assertTrue(r["findings"][0]["boundary_only"])
        self.assertFalse(r["findings"][0]["center"])

    def test_support_only_and_missing_zone(self):
        code = self.code.replace(END, "\n; FEATURE: Support interface\nG1 X3 Y2\nG1 X4 E.1"+END)
        zones = [dict(layers=[2, 2], box=[3, 1.9, 4, 2.1])]
        self.spec.update({"03":dict(no_bridge=zones), "10":dict(avoid=zones)})
        r = self.check_plate("03,10", 1, code=code)
        for check in r.values():
            self.assertEqual(check["findings"][0]["role"], "Support interface")
        zones[0]["label"] = 77
        zones.append(dict(layers=[3, 4]))
        r = self.check_plate("03,10", 2, code=code)
        for check in r.values():
            self.assertEqual(len(check["findings"]), 1)
            self.assertIn("対応", str(check["missing"]))
