"""Offline tests. No slicer, printer or network required."""
import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
import shapely as sh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import audit
import geometry as g
import metrics as m
from paths import Job, Move, parse

HEADER = """; BambuStudio 02.09.02.65
; total layer number: 1
; print_sequence = by layer
; filament_nozzle_map = 0,1,0
; nozzle_diameter = 0.4
M83
G90
G1 X1 Y1 Z.2 F120
; CHANGE_LAYER
; Z_HEIGHT: .2
; LAYER_HEIGHT: .2
; OBJECT_ID: 77
; FEATURE: Outer wall
; LINE_WIDTH: .4
"""
END = "\n; MACHINE_END_GCODE_START"


def path(text):
    return parse((HEADER+text+END).splitlines())


def move(a=1, b=9, y=1, layer=1, role="Outer wall", slot=1, width=1., start=True):
    return Move(layer, layer*.2, .2, 77, role, slot, 0, sh.LineString([(a, y), (b, y)]),
                width, 60, 1., 1, start)


def job(*moves):
    j = Job(version="02.09.02.65")
    for x in moves:
        j.layers.setdefault(x.layer, []).append(x)
        j.heights[x.layer] = x.z, x.height
    return j


def raw(total=1, main=.8, changes=0):
    return dict(filaments=[dict(id=1, total_used_g=total, main_used_g=main)],
                total_predication=10, filament_change_times=changes)


class Changes(unittest.TestCase):
    def test_unknown_and_broken_tool_tags(self):
        j = path("T0\nG1 X2 E1\n; NOZZLE_CHANGE_START OF0 NF1 ON0 NN1\nT1\nG1 X3 E1")
        self.assertIsNone(m.selections(j)[0]["tool_changes"])
        j = path("T0\nG1 X2 E1\nM221 S95\nG1 X3 E1")
        self.assertIn("flow", j.problems)
        with self.assertRaises(ValueError):
            parse((HEADER.replace("M83", "")+"T0\nG1 X2 E1"+END).splitlines())
        with self.assertRaises(ValueError):
            parse(("G20\n"+HEADER+"T0\nG1 X2 E1"+END).splitlines())

    def test_independent_then_shared(self):
        j = path("""T0
G1 X2 E.2
T1
T255
T1000
G1 X3 E.2
T0
G1 X4 E.2
T2
G1 X5 E.2
T2
G1 X6 E.2
T1""")
        data, _ = m.selections(j)
        self.assertEqual([data[k] for k in ("material_changes", "tool_changes", "same_nozzle_changes")],
                         [3, 2, 1])
        self.assertEqual(data["runs"][-1]["resident"], 1)

    def test_per_tool_history_after_intervening_tool(self):
        j = path("T0\nG1 X2 E1\nT1\nG1 X3 E1\nM1020 S2 H0\nG1 X4 E1")
        data, _ = m.selections(j)
        self.assertEqual(data["same_nozzle_changes"], 1)
        self.assertEqual(data["tool_changes"], 2)
        self.assertEqual(data["runs"][-1]["resident"], 1)

    def test_missing_selection(self):
        for cmd in ("M620 S0A\nG1 X2 E1", "T1\nG1 X2 E1\nM620 S0A\nG1 X3 E1"):
            d, _ = m.selections(path(cmd))
            self.assertIsNone(d["material_changes"])
            self.assertIsNone(d["tool_changes"])
        j = parse((HEADER.replace(" = 0,1,0", " = ")+"T1\nG1 X2 E1\nT0\nG1 X3 E1"+END).splitlines())
        d, _ = m.selections(j)
        self.assertEqual(d["material_changes"], 1)
        self.assertIsNone(d["same_nozzle_changes"])

    def test_annotations_and_tower_exclude_purge(self):
        j = parse((HEADER.replace("0,1,0", "0,0,0") + """T0
G1 X2 E1
; NOZZLE_CHANGE_START OF0 NF1 ON0 NN0
; NOZZLE_CHANGE_END OF0 NF1 ON0 NN0
T1
; FLUSH_START
G1 X3 E42
; FLUSH_END
; FEATURE: Prime tower
G1 E-.8
G1 E.8
G1 X4 E1
; FEATURE: Outer wall
G1 X5 E.2""" + END).splitlines())
        j.settings.update(filament_diameter="2,2", filament_density="1,1")
        r = m.changes(raw(changes=1), j, {"require_tower":True})
        self.assertEqual(r["count"], 0)
        d = r["data"]
        self.assertAlmostEqual(d["tower_command_g"], math.pi/1000)
        self.assertAlmostEqual(d["total_minus_main_g"], .2)
        self.assertEqual(d["total_g"], 1)
        self.assertEqual(d["flush_tags"], 1)
        self.assertEqual(d["runs"][-1]["first_model"]["xy_mm"], [4, 1])
        self.assertTrue(d["runs"][-1]["tower_before_model"])

    def test_nominal_and_missing(self):
        j = path("T0\nG1 X2 E1\nT1\nG1 X3 E1")
        self.assertEqual(m.changes(raw(), j, {})["count"], 0)
        self.assertEqual(m.changes(raw(), j, {"require_tower":True})["count"], 1)
        self.assertEqual(m.changes(raw(main=2), j, {})["count"], 1)
        self.assertEqual(m.changes(raw(main=None), j, {})["status"], "unknown")
        self.assertTrue(m.changes(raw(), j, {"required_materials":[3]})["findings"])
        self.assertEqual(m.waste(j, {})["status"], "not_applicable")

    def test_motion_and_truncation(self):
        j = path("T0\nM82\nG92 E42\nG91\nG1 X1 E43\nG3 X1 Y1 I0 J1 E44")
        self.assertAlmostEqual(sum(x.e for x in j.moves()), 2)
        self.assertAlmostEqual(list(j.moves())[1].line.length, math.pi/2, places=2)
        for text in ("T1\nG1 X2 E1\nG20", "T1\nG1 X2 E1\n; CHANGE_LAYER",
                     "T1\nG1 X2 E1\n; FLUSH_START", "T1\nG1 E1"):
            with self.assertRaises(ValueError):
                path(text)
        with self.assertRaises(ValueError):
            parse((HEADER+"T0\nG1 X2 E1").splitlines())


class Geometry(unittest.TestCase):
    def test_invalid_zones_and_missing_section(self):
        j = job(move())
        self.assertEqual(g.finishes(j, dict(avoid=[dict(layers=[1, 1], box=[50, 50, 60, 60])]))["status"],
                         "unknown")
        tri = np.zeros((1, 3, 3))
        r = g.artwork(j, {77:[("1", tri)]}, [dict(label=77, layers=[1], materials=[2])])
        self.assertEqual(r["status"], "unknown")
        self.assertIsNone(r["count"])

    def test_02_uses_existing_gap_cli(self):
        args = SimpleNamespace(out=Path("unused"), baseline=None, gcode=Path("plate_1.gcode"),
                               plate=1, project=Path("same.3mf"))
        for rc in (0, 1):
            summary = dict(total=rc, layers=4, min_area_mm2=.05,
                           parts=[dict(label=77, gaps=[dict(id=1)] if rc else [])])
            with patch.object(audit.subprocess, "run", return_value=SimpleNamespace(returncode=rc)) as invoke, \
                    patch.object(audit, "read_json", return_value=summary):
                self.assertEqual(audit.first_layer(args, {})["count"], rc)
                self.assertIn("--fail-on-gaps", invoke.call_args.args[0])
                self.assertIn("--gcode", invoke.call_args.args[0])
        with patch.object(audit.subprocess, "run", return_value=SimpleNamespace(returncode=2, stderr="missing")):
            with self.assertRaises(ValueError):
                audit.first_layer(args, {})
        args.baseline = Path("old.3mf")
        with self.assertRaises(ValueError):
            audit.first_layer(args, {})

    def test_placement_width_and_tools(self):
        j = job(move(.5, 9.5))
        j.settings.update(printer_model="X", curr_bed_type="bed", nozzle_diameter="0.4",
                          filament_ids="A", printable_area="0x0,10x0,10x10,0x10", printable_height=".2")
        tool = dict(materials=[1], diameter=.4)
        j.settings["filament_colour"] = "#FFFFFF"
        spec = dict(hardware=dict(printer_model="X", bed="bed", tools={"0":tool},
                                  loaded={"1":{"id":"A", "color":"#FFFFFF"}}))
        def check(data):
            return g.placement(j, dict(nozzle_diameter=["0.4"]), {77:SimpleNamespace(name="p")}, data)
        self.assertEqual(check({})["status"], "unknown")
        self.assertEqual(check(spec)["count"], 0)
        tool["height"] = .19
        self.assertEqual(check(spec)["count"], 1)
        tool["height"] = .2
        tool["materials"] = []
        self.assertEqual(check(spec)["count"], 1)
        j.layers[1].append(move(1, 9.51, role="Prime tower"))
        self.assertEqual(check(spec)["count"], 2)

    def test_span_central_pier_and_collinear_commands(self):
        j = job(move(0, 1), move(5, 6), move(10, 11), move(0, 4, layer=2, role="Bridge"),
                move(4, 11, layer=2, role="Bridge", start=False))
        r = g.bridges(j, {"max_span_mm":3})
        self.assertEqual(r["count"], 0)
        spans = r["data"]["spans"]
        self.assertEqual([p["length_mm"] for p in spans], [3, 3])
        self.assertEqual(spans[0]["anchors_mm"], [1.5, 2])
        self.assertEqual(g.bridges(j, {"max_span_mm":2.999})["count"], 2)
        self.assertEqual(g.bridges(j, {})["status"], "measured")

    def test_no_anchor_partial_and_forbidden(self):
        j = job(move(), move(y=1.75, layer=2))
        r = g.bridges(j, dict(no_bridge=[dict(box=[2, 1, 3, 2], layers=[2, 2])]))
        self.assertEqual(r["count"], 1)
        self.assertTrue(r["findings"][0]["partial_overlap"])
        self.assertEqual(r["findings"][0]["kind"], "unanchored")
        j.layers[2] = [move(5, 11, layer=2)]
        self.assertEqual(g.bridges(j, {})["data"]["by_kind"], {"cantilever":1})
        j.heights[2] = (.6, .2)
        self.assertEqual(g.bridges(j, {})["status"], "unknown")

    def test_color_occluded_and_opening(self):
        tri = np.zeros((1, 3, 3))
        spec = [dict(label=77, layers=[1], materials=[2], continuous=True,
                     openings=[[[2, .8], [2, 1.2], [3, 1.2], [3, .8]]])]
        with patch.object(g, "slice_mesh", return_value=sh.box(1, .5, 9, 1.5)):
            for j, count in [(job(move()), 2), (job(move(slot=2)), 1),
                             (job(move(b=3, slot=2), move(a=6, slot=2)), 2)]:
                r = g.artwork(j, {77:[("2", tri)]}, spec)
                self.assertEqual(r["count"], count)

    def test_variable_height_solid_interruption(self):
        j = job(move(), move(layer=2), move(layer=3, role="Bridge"), move(layer=4))
        j.layers[2][0].height = .3
        s = dict(label=77, xy=[5, 1], direction="up", surface_z=0, min_mm=.4)
        self.assertEqual(g.thickness(j, [s])["count"], 0)
        self.assertEqual(g.thickness(j, [dict(s, min_mm=.401)])["count"], 1)
        r = g.thickness(j, [dict(s, direction="down", surface_z=.8)])
        self.assertAlmostEqual(r["data"][0]["solid_mm"], .2)
        self.assertEqual(r["data"][0]["other_layers"], {"Bridge":[3]})

    def test_avoid_support_and_seam(self):
        j = job(move(), move(role="Support interface"))
        self.assertEqual(g.finishes(j, {})["status"], "measured")
        self.assertEqual(g.finishes(j, dict(avoid=[dict(layers=[1, 1], box=[0, 0, 1, 1])]))["count"], 2)

    def test_flow_time_independent(self):
        j = job(move())
        j.settings.update(filament_max_volumetric_speed=str(math.pi/8), filament_diameter="2",
                          slow_down_for_layer_cooling="1", slow_down_layer_time="4")
        self.assertEqual(m.flow(j, {})["status"], "unknown")
        self.assertEqual(m.flow(j, dict(layer_seconds={"1":4}))["count"], 0)
        j.layers[1][0].feed += 1
        self.assertEqual(m.flow(j, dict(layer_seconds={"1":3.99}))["count"], 2)
        self.assertTrue(m.flow(j, {})["findings"])


class Measurements(unittest.TestCase):
    def test_fit(self):
        s = dict(hole_mm=[2.26, 2.26], shaft_mm=[2, 2], hole_error_mm=.01,
                 shaft_error_mm=.01, required_mm=[.24, .28])
        self.assertIsNone(m.fit(s)["data"]["radial_mm"])
        self.assertEqual(m.fit(s)["count"], 0)
        self.assertEqual(m.fit(dict(s, required_mm=[.25, .3]))["count"], 1)
        self.assertAlmostEqual(m.fit(dict(s, round_coaxial=True))["data"]["radial_mm"][0], .12)

    def test_load_lift(self):
        s = dict(load_N=5, required_N=5, cycles=10, required_cycles=10, direction="Z",
                 cracked=False, set_mm=.1, max_set_mm=.1)
        self.assertEqual(m.load_test(s)["count"], 0)
        self.assertEqual(m.load_test(dict(s, cracked=True))["count"], 1)
        self.assertIsNone(m.load_test(dict(s, cycles=9))["count"])
        self.assertEqual(m.adhesion(dict(lift_mm=[.1, .2, 0, 0], max_lift_mm=.2), {})["count"], 0)
        self.assertEqual(m.adhesion(dict(lift_mm=[.21, 0, 0, 0], max_lift_mm=.2), {})["count"], 1)

    def test_recovered_mass(self):
        j = job(move(), move(slot=2))
        j.settings.update(filament_ids="A;A", filament_type="PLA;PLA")
        rec = dict(good=2, tower_g=1, ejected_g=3, support_g=0, brim_g=0, rejects_g=0, other_g=0,
                   quality_ok=True, total_error_g=.1, seconds=120)
        s = dict(same_material=True, comparable=True, before=rec, after=dict(rec, ejected_g=2))
        self.assertEqual(m.waste(j, {})["status"], "unknown")
        self.assertEqual(m.waste(j, s)["data"]["saved_g_per_good"], .5)
        self.assertEqual(m.waste(j, dict(s, after=dict(rec, ejected_g=2.8)))["count"], 1)
        j.settings["filament_ids"] = "A;B"
        self.assertEqual(m.waste(j, s)["count"], 1)


if __name__ == "__main__":
    unittest.main()
