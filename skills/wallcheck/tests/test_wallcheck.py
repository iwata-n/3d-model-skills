"""Regression fixtures in millimetres, independent of any particular model repository."""
import contextlib
import io
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest
import zipfile

import numpy as np
import shapely as shp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from wallcheck import Model, analyze, main, read_3mf, thin_strips


def prism(bottom, h=1.2):
    ring = [(x, y, z) for z in (0, h) for x, y in bottom]
    faces = [(0, 2, 1), (2, 0, 3), (4, 5, 6), (6, 7, 4)]
    for i in range(4):
        j = (i + 1) % 4
        faces.extend([(i, j, j + 4), (i, j + 4, i + 4)])
    return np.array(ring, float)[faces]


def slab(w, x=0, h=1.2):
    return prism([(x, 0), (x + w, 0), (x + w, 3), (x, 3)], h)


def run(*tri, **settings):
    return analyze(Model("test", [], list(tri)), **settings)[0]["findings"]


def binary(path, tri):
    with path.open("wb") as f:
        f.write(struct.pack("<80sI", b"solid binary", len(tri)))
        for face in tri:
            f.write(struct.pack("<12fH", 0, 0, 0, *face.ravel(), 0))


def example_3mf(path):
    # Two 0.3 mm color parts touch. Each part has an external Production reference.
    mesh = slab(.03, h=.12)
    points, faces = np.unique(mesh.reshape(-1, 3), return_inverse=True, axis=0)
    vertices = "".join(f'<vertex x="{x}" y="{y}" z="{z}"/>' for x, y, z in points)
    triangles = "".join(f'<triangle v1="{a}" v2="{b}" v3="{c}"/>'
                        for a, b, c in faces.reshape(-1, 3))
    prefix = '<model unit="centimeter" xmlns="urn:core" xmlns:p="urn:production"><resources>'
    part = (prefix + f'<object id="1"><mesh><vertices>{vertices}</vertices>'
            f'<triangles>{triangles}</triangles></mesh></object></resources></model>')
    color = '<component objectid="1" p:path="/3D/Objects/test.model"'
    body = (prefix + f'<object id="2"><components>{color}/>{color} '
            'transform="1 0 0 0 1 0 0 0 1 0.03 0 0"/></components></object>'
            '</resources><build><item objectid="2" transform="0 1 0 -1 0 0 0 0 1 4 7 0"/>'
            '<item objectid="2" transform="0 1 0 -1 0 0 0 0 1 9 7 0"/></build></model>')
    config = '<config><object id="2"><metadata key="name" value="Lid"/></object>'
    for i in (1, 2):
        config += (f'<plate><metadata key="plater_id" value="{i}"/><model_instance>'
                   f'<metadata key="object_id" value="2"/><metadata key="instance_id" value="{i-1}"/>'
                   '</model_instance></plate>')
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("3D/3dmodel.model", body)
        z.writestr("3D/Objects/test.model", part)
        z.writestr("Metadata/model_settings.config", config + "</config>")
        z.writestr("Metadata/project_settings.config",
                   '{"nozzle_diameter":["0.8"],"layer_height":"0.2"}')


class GeometryTests(unittest.TestCase):
    def test_tapered_fin_and_stop(self):
        # A stop beside a tapered fin. The same stop alone must pass.
        stop = slab(2)
        fin = prism([(0, 3), (2.0, 3), (2.0, 3.25), (0, 3.5)], 6.0)
        self.assertFalse(run(stop))
        flag, = run(stop, fin + [0, .28, 0])
        self.assertAlmostEqual(flag["min_width_mm"], .25, places=4)
        self.assertAlmostEqual(flag["bounds_mm"][1][0], 2.0, places=4)
        self.assertAlmostEqual(flag["height_estimate_mm"], 6.0, places=4)
        # In contact with the stop, only the 4.8 mm above it is a thin wall.
        joined, = run(stop, fin)
        self.assertAlmostEqual(joined["height_estimate_mm"], 4.8, places=4)

    def test_rotation_translation(self):
        a = .377
        turn = np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])
        flag, = run(slab(.25) @ turn + [34, 52, -5])
        self.assertAlmostEqual(flag["min_width_mm"], .25, places=4)
        self.assertEqual(flag["samples"], [1, 10])

    def test_equal_and_overrides(self):
        self.assertFalse(run(slab(.4)))
        self.assertFalse(run(slab(.32), nozzle=.2))
        self.assertTrue(run(slab(.4), nozzle=.2, limit=.6))

    def test_height_and_length(self):
        self.assertFalse(run(slab(.2, h=.24)))
        self.assertTrue(run(slab(.2, h=.24), min_height=0))
        self.assertFalse(run(slab(.2), min_length=3.5))

    def test_interface_and_air(self):
        self.assertFalse(run(slab(.3), slab(.3, x=.3)))
        self.assertFalse(run(slab(1), slab(1, x=1.15)))

    def test_hole(self):
        solid = shp.box(0, 0, 5, 5) - shp.box(.23, 1, 4, 4)
        strip, = thin_strips(shp.orient_polygons(solid), .4)
        self.assertAlmostEqual(strip.width, .23)

    def test_overlapping_without_material(self):
        # A narrow air gap between otherwise thick shapes cannot be a wall.
        shape = shp.box(0, 0, 6, 6) - shp.box(2.9, 1, 3.1, 5)
        self.assertFalse(thin_strips(shp.orient_polygons(shape), .4))


class CommandTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)

    def call(self, *args):
        with contextlib.redirect_stdout(io.StringIO()) as out, contextlib.redirect_stderr(io.StringIO()):
            result = main(list(map(str, args)))
        return result, out.getvalue()

    def test_assembly(self):
        path = self.path / "組立.3mf"
        example_3mf(path)
        model, = read_3mf(path)
        self.assertEqual(model.plates, [1, 2])
        result, _ = analyze(model)
        self.assertEqual(result["size_mm"], [30, .6, 1.2])
        self.assertEqual(result["section_count"], 6)
        flag, = result["findings"]
        self.assertAlmostEqual(flag["min_width_mm"], .6)
        status, report = self.call(path, "--plate", "2", "--object", "lid",
                                   "--nozzle", ".4", "--json", "-")
        self.assertEqual(status, 0)
        self.assertEqual(json.loads(report)["files"][0]["objects"][0]["plates"], [2])
        self.assertEqual(self.call(path, "--plate", "3")[0], 2)

    def test_reports_and_batch(self):
        binary(self.path / "a.stl", slab(.22))
        binary(self.path / "b.STL", slab(1))
        h, j = self.path / "result.html", self.path / "report.json"
        self.assertEqual(self.call(self.path, "--html", h, "--json", j)[0], 1)
        self.assertIn("<svg", h.read_text(encoding="utf-8"))
        self.assertEqual(json.loads(j.read_text(encoding="utf-8"))["findings"], 1)

    def test_ascii(self):
        path = self.path / "a.stl"
        body = "solid example\n"
        for face in slab(.33):
            body += "facet normal 0 0 0\nouter loop\n"
            body += "".join(f"vertex {x} {y} {z}\n" for x, y, z in face)
            body += "endloop\nendfacet\n"
        path.write_text(body + "endsolid example\n", encoding="ascii")
        self.assertEqual(self.call(path)[0], 1)

    def test_errors_have_priority(self):
        binary(self.path / "open.stl", slab(1)[:-1])
        binary(self.path / "thin.stl", slab(.1))
        (self.path / "broken.3mf").write_bytes(b"broken")
        status, data = self.call(self.path, "--json", "-")
        self.assertEqual(status, 2)
        self.assertEqual(json.loads(data)["errors"], 2)
        self.assertEqual(json.loads(data)["findings"], 1)
        self.assertEqual(json.loads(data)["status"], "unknown")
        self.assertIsNone(json.loads(data)["count"])

    def test_nothing_processed_is_not_clean(self):
        status, data = self.call(self.path / "absent.stl", "--json", "-")
        result = json.loads(data)
        self.assertEqual((status, result["status"], result["count"]), (2, "unknown", None))
        self.assertTrue(result["files"][0]["error"])

    def test_opposite_faces_only_in_memory(self):
        tri = slab(.27)
        internal = tri[[0, 3, 6], 0]
        path = self.path / "legacy.stl"
        binary(path, np.concatenate((tri, [internal, internal[::-1]])))
        original = path.read_bytes()
        status, data = self.call(path, "--json")
        self.assertEqual(status, 1)
        self.assertEqual(json.loads(data)["files"][0]["objects"][0]["cancelled_pairs"], 1)
        self.assertEqual(path.read_bytes(), original)
        binary(path, np.concatenate((tri, [internal, internal])))
        self.assertEqual(self.call(path)[0], 2)


if __name__ == "__main__":
    unittest.main()
