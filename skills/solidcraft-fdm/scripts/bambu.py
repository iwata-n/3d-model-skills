"""Read the build and matching Bambu Studio extrusion paths, in plate coordinates."""

from collections import defaultdict
from dataclasses import dataclass
import json
import math
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
import shapely as sh


@dataclass
class Part:
    label: int
    name: str
    surface: sh.Geometry
    left: float
    top: float
    materials: frozenset | None = None


@dataclass
class PathLine:
    line: sh.LineString
    width: float
    feature: str
    slot: int | None


def metadata(node):
    return {m.get("key"): m.get("value") for m in node.findall("metadata")}


def transform(node):
    # 3MF uses row vectors. A component's transform precedes its parent's.
    matrix = np.eye(4)
    if node.get("transform"):
        matrix[:, :3] = np.array(node.get("transform").split(), float).reshape(4, 3)
    return matrix


def unique(nodes, key, field):
    indexed = {}
    for node in nodes:
        value = key(node)
        if value in indexed:
            raise ValueError(f"重複する {field} {value}")
        indexed[value] = node
    return indexed


def check_archive(archive):
    if sum(entry.file_size for entry in archive.infolist()) > 512 * 1024**2:
        raise ValueError("3MFの展開サイズが512 MiB超")


def read_plate(project, plate, *, sections=None, plate_ids=None):
    """Select printable instances and union only their flat bed-contact triangles."""
    with ZipFile(project) as archive:
        check_archive(archive)
        config = ET.fromstring(archive.read("Metadata/model_settings.config"))
        settings = json.loads(archive.read("Metadata/project_settings.config"))
        plates = unique(config.findall("plate"), lambda p: int(metadata(p)["plater_id"]), "plater_id")
        if plate_ids is not None:
            plate_ids.update(plates)
        if plate not in plates:
            raise ValueError(f"plate {plate} が見つからない。選択可能 {sorted(plates)}")
        objects = unique(config.findall("object"), lambda o: o.attrib["id"], "object id")
        overrides = {"wall_filament", "sparse_infill_filament", "solid_infill_filament"}
        ranges = "Metadata/layer_config_ranges.xml"
        overridden = set()
        if ranges in archive.namelist():
            for obj in ET.fromstring(archive.read(ranges)).findall("object"):
                if any(opt.get("opt_key") in overrides | {"extruder"} for opt in obj.iter("option")):
                    overridden.add(obj.get("id"))
        root = "3D/3dmodel.model"
        model = ET.fromstring(archive.read(root))
        items = defaultdict(list)
        for item in model.findall("{*}build/{*}item"):
            items[item.get("objectid")].append(item)

        resources = {}

        def meshes(ref, filename, parent, seen=()):
            filename = next(
                (v.lstrip("/") for k, v in ref.items() if k.split("}")[-1] == "path"), filename
            )
            if filename not in resources:
                doc = model if filename == root else ET.fromstring(archive.read(filename))
                if doc.get("unit", "millimeter") != "millimeter":
                    raise ValueError("3MFの単位はmmのみ対応")
                resources[filename] = unique(doc.findall("{*}resources/{*}object"),
                                             lambda o: o.attrib["id"], "resource id")
            key = (filename, ref.attrib["objectid"])
            if key in seen or len(seen) >= 64:
                raise ValueError(f"循環する3MF参照 {key}")
            obj = resources[filename][key[1]]
            matrix = transform(ref) @ parent
            mesh = obj.find("{*}mesh")
            if mesh is not None:
                verts = np.array([[v.attrib[k] for k in "xyz"]
                                  for v in mesh.findall("{*}vertices/{*}vertex")], float)
                triangles = mesh.findall("{*}triangles/{*}triangle")
                faces = np.array([[t.attrib[k] for k in ("v1", "v2", "v3")]
                                  for t in triangles], int)
                painted = any(
                    any("paint" in k or k in {"pid", "p1", "p2", "p3"} for k in t.keys())
                    for t in triangles)
                yield verts @ matrix[:3, :3] + matrix[3, :3], faces, key[1], painted
            for child in obj.findall("{*}components/{*}component"):
                yield from meshes(child, filename, matrix, (*seen, key))

        parts = {}
        for node in plates[plate].findall("model_instance"):
            info = metadata(node)
            oid = info["object_id"]
            item = items[oid][int(info.get("instance_id", "0"))]
            if item.get("printable") in {"0", "false"}:
                continue
            label = int(info["identify_id"])
            if label in parts:
                raise ValueError(f"重複する identify_id {label}")
            obj = objects[oid]
            if any(p.get("subtype", "normal_part") != "normal_part" for p in obj.findall("part")):
                raise ValueError(f"{label} にモディファイアまたは負のパーツあり。通常パーツのみ対応")
            solids = list(meshes(item, root, np.eye(4)))
            bounds = np.vstack([s[0] for s in solids])
            lo, hi = bounds.min(axis=0), bounds.max(axis=0)
            # Bambu Studio stores all plates in a grid with 20% spacing.
            offset = np.zeros(2)
            if plate > 1:
                bed = np.array([p.split("x") for p in settings["printable_area"]], float)
                pitch = np.ptp(bed, axis=0) * 1.2
                center = (bed.min(axis=0) + bed.max(axis=0)) / 2
                offset = np.rint(((lo[:2] + hi[:2]) / 2 - center) / pitch) * pitch
            faces = []
            assignments = unique(obj.findall("part"), lambda p: p.attrib["id"], "part id")
            unresolved = oid in overridden or any(
                m.get(key) not in (None, 0, "0") for key in overrides
                for m in (settings, metadata(obj), *(metadata(p) for p in assignments.values())))
            materials = set()
            for verts, triangles, part_id, painted in solids:
                override = metadata(assignments[part_id]).get("extruder") if part_id in assignments else None
                slot = override or metadata(obj).get("extruder")
                if unresolved or painted or (assignments and part_id not in assignments):
                    slot = None
                materials.add(int(slot) if slot and slot.isdecimal() and int(slot) > 0 else None)
                if sections is not None:
                    sections.setdefault(label, []).append(
                        (slot, verts[triangles] - [*offset, lo[2]]))
                flat = np.abs(verts[:, 2] - lo[2]) < 1e-6
                floor = triangles[flat[triangles].all(axis=1)]
                faces.extend(sh.polygons(verts[floor, :2] - offset))
            surface = sh.union_all(faces)
            if not surface.area:
                raise ValueError(f"{label} に平らな接地面なし")
            parts[label] = Part(label, metadata(obj).get("name") or oid, surface,
                                lo[0] - offset[0], hi[1] - offset[1],
                                frozenset(materials) if None not in materials else None)
        if not parts:
            raise ValueError("対象プレートに造形対象なし")
        return parts, settings.get("filament_colour", [])


def arc(start, end, args, clockwise):
    if not ({"I", "J"} & args.keys()) or "R" in args:
        raise ValueError("円弧は I/J 指定のみ対応")
    cx, cy = start[0] + args.get("I", 0), start[1] + args.get("J", 0)
    radius = math.hypot(start[0] - cx, start[1] - cy)
    first = math.atan2(start[1] - cy, start[0] - cx)
    last = math.atan2(end[1] - cy, end[0] - cx)
    sign = -1 if clockwise else 1
    span = (math.tau if start == end else ((last - first) * sign) % math.tau) * sign
    # Match the original audit's sampling density, including the exact endpoints.
    count = 2 + int(abs(span) * radius * 28)
    if not radius or count > 100_000:
        raise ValueError("円弧の半径または長さが範囲外")
    angles = np.linspace(first, first + span, count)[1:-1]
    middle = [(cx + radius * math.cos(t), cy + radius * math.sin(t)) for t in angles]
    return [start, *middle, end]


ARG = re.compile(r"([XYZEFIJRPSH])\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+))")
EXCLUDED = {"Support", "Support interface", "Support transition", "Support ironing",
            "Prime tower", "Skirt", "Brim", "Custom"}


def m1020_slot(code, row, material_count):
    """Return a 1-based slot. ARG alone would accept the numeric prefix of S0bad."""
    error = f"{row}行 M1020の材料ID不明"
    if "S" not in code:
        raise ValueError(f"{error}（S欠落）")
    if code.count("S") != 1:
        raise ValueError(f"{error}（S重複）")
    match = re.search(r"\sS\s*([0-9]{1,3})(?=\s|$|H[0-9]+(?:\s|$))", code)
    if not match or int(match[1]) >= material_count:
        raise ValueError(f"{error}（S不正、許容範囲は整数0〜{material_count-1}）")
    return int(match[1]) + 1


class Retractions:
    """Only the portion of E beyond this tool's outstanding retraction deposits material."""
    def __init__(self):
        self.remaining = defaultdict(float)

    def advance(self, tool, delta, stationary):
        debt = self.remaining[tool]
        remaining = max(0., debt - delta)
        # Studio rounds split wipe segments to 0.00001 mm.
        if stationary and delta > 0 and remaining < 1e-4:
            remaining = 0.
        self.remaining[tool] = remaining
        net = max(0., delta - debt)
        return 0. if debt and net < 1e-10 else net


def read_paths(lines, layers, *, missing=None, material_count=None):
    """Collect object extrusion. Pass a missing list to keep paths with unresolved slots."""
    paths = defaultdict(list)
    layer = 0
    label = width = None
    feature = ""
    relative = relative_e = False
    x = y = e = 0.0
    slot = 1
    material_count = min(255, material_count or 255)
    tools = {}
    retractions = Retractions()
    changing = flushing = wiping = False
    for row, raw in enumerate(lines, 1):
        line = raw.strip()
        if line in {"; CHANGE_LAYER", ";LAYER_CHANGE"}:
            layer += 1
            label = None
            if layer > layers:
                break
        elif line.startswith(("; OBJECT_ID:", "; start printing object, unique label id:")):
            label = int(line.split(":")[-1])
        elif line.startswith("; stop printing object"):
            label = None
        elif line.startswith("; LINE_WIDTH:"):
            width = float(line.split(":")[-1])
        elif line.startswith("; FEATURE:"):
            feature = line.split(":", 1)[1].strip()
        elif line.startswith("; print_sequence = by object"):
            raise ValueError("オブジェクト順の造形は非対応")
        elif line.startswith("; filament_nozzle_map = "):
            tools = dict(enumerate(map(int, re.split("[,;]", line.split("=", 1)[1])), 1))
            material_count = min(material_count, len(tools))
        elif line.startswith(("; filament_ids = ", "; filament_colour = ")):
            material_count = min(material_count, len(re.split("[,;]", line.split("=", 1)[1])))
        elif line.startswith("; FilamentChangeGCode"):
            changing = line.endswith("Start")
        elif line.startswith(("; FLUSH_", "; VFLUSH_")):
            flushing = line.endswith("START")
        elif line in ("; WIPE_START", "; WIPE_END"):
            wiping = line.endswith("START")
        elif not line or line.startswith(";"):
            continue
        else:
            code = line.split(";", 1)[0].strip()
            cmd = code.split()[0]
            if cmd in ("G90", "G91"):
                relative = cmd == "G91"
            elif cmd in ("M82", "M83"):
                relative_e = cmd == "M83"
            elif re.fullmatch(r"T\d+", cmd) or cmd == "M1020":
                if cmd == "M1020":
                    try:
                        slot = m1020_slot(code, row, material_count)
                    except ValueError as error:
                        if missing is None:
                            raise
                        missing.append(str(error))
                        slot = None
                        continue
                else:
                    idx = int(cmd[1:])
                    if idx >= 255:
                        continue
                    slot = idx + 1
                fields = dict(ARG.findall(code))
                if "H" in fields:
                    tools[slot] = int(fields["H"])
            elif match := re.match(r"M620\s+S(\d{1,2})A\b", code):
                if slot is not None:  # Preparation alone cannot resolve an invalid M1020.
                    slot = int(match[1]) + 1
            elif cmd in ("G92", "G0", "G1", "G2", "G3"):
                a = {key: float(value) for key, value in ARG.findall(code)}
                if cmd == "G92":
                    x, y, e = a.get("X", x), a.get("Y", y), a.get("E", e)
                    continue
                start = (x, y)
                x = x + a.get("X", 0) if relative else a.get("X", x)
                y = y + a.get("Y", 0) if relative else a.get("Y", y)
                delta = a.get("E", 0) if relative_e else a.get("E", e) - e
                e += delta
                if not layer or changing or flushing:
                    continue
                stationary = start == (x, y) and cmd not in ("G2", "G3")
                net = retractions.advance(tools.get(slot, ("slot", slot)), delta, stationary)
                if stationary or not net or wiping or label is None or feature in EXCLUDED:
                    continue
                if net < delta - 1e-5:
                    raise ValueError("復帰とXY押出が同一命令")
                if width is None or not (0 < width < 10):
                    raise ValueError(f"第{layer}層 {label} に有効な LINE_WIDTH なし")
                points = (arc(start, (x, y), a, cmd == "G2") if cmd in ("G2", "G3")
                          else [start, (x, y)])
                paths[label, layer].append(PathLine(sh.LineString(points), width, feature, slot))
    if layer < layers:
        raise ValueError(f"G-code は {layer} 層。--layers を確認")
    if not paths:
        raise ValueError("オブジェクト別の押出経路なし。Bambu Studio の注釈付きG-codeを指定")
    return paths


def load_gcode(path, layers, *, missing=None, material_count=None):
    with path.open(encoding="utf-8-sig") as stream:
        return read_paths(stream, layers, missing=missing, material_count=material_count)
