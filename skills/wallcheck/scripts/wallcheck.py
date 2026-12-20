"""Measure thin upright walls in horizontal FDM sections. All coordinates in mm."""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
import hashlib
import html
import json
import math
from pathlib import Path
import posixpath
import struct
import sys
from urllib.parse import unquote
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import shapely as shp

VERSION = "1.0.0"
EPS = 1e-5


@dataclass
class Model:
    name: str
    plates: list[int]
    parts: list[np.ndarray]  # each part is (n,3,3) triangles
    nozzle: float | None = None
    layer: float | None = None
    cancelled_pairs: int = 0


def check_mesh(vertices, faces, *, clean=True):
    if not len(faces) or not np.isfinite(vertices).all():
        raise ValueError("空のメッシュ、または不正な座標")
    if faces.min() < 0 or faces.max() >= len(vertices):
        raise ValueError("頂点番号が範囲外")
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    edges.sort(axis=1)
    _, counts = np.unique(edges[:, 0] * np.int64(len(vertices)) + edges[:, 1],
                          return_counts=True)
    if np.all(counts == 2):
        return vertices[faces], 0
    if clean:
        # Some legacy exports contain opposite-winding coincident triangles.
        # Cancel only exact pairs, and require a closed remaining surface.
        _, group, freq = np.unique(np.sort(faces, axis=1), axis=0,
                                   return_inverse=True, return_counts=True)
        group = group.ravel()
        duplicate = freq[group] == 2
        if duplicate.any():
            pair = faces[duplicate][np.argsort(group[duplicate])].reshape(-1, 2, 3)
            parity = ((pair[:, :, 0] < pair[:, :, 1]) ^
                      (pair[:, :, 1] < pair[:, :, 2]) ^
                      (pair[:, :, 2] < pair[:, :, 0]))
            if np.all(parity[:, 0] != parity[:, 1]):
                mesh, _ = check_mesh(vertices, faces[~duplicate], clean=False)
                return mesh, len(pair)
    raise ValueError("閉じていない、または非多様体のメッシュ")


def read_stl(path):
    raw = path.read_bytes()
    if len(raw) >= 84 and len(raw) == 84 + struct.unpack_from("<I", raw, 80)[0] * 50:
        dt = np.dtype([("n", "<f4", 3), ("xyz", "<f4", (3, 3)), ("attr", "<u2")])
        pts = np.frombuffer(raw, dt, offset=84)["xyz"].reshape(-1, 3).astype(float)
    else:
        lines = raw.decode("ascii").splitlines()
        pts = np.array([line.split()[1:] for line in lines
                        if line.strip().lower().startswith("vertex")], dtype=float)
        if pts.ndim != 2 or pts.shape[1] != 3 or len(pts) % 3:
            raise ValueError("STLの三角形データが不正")
    vertices, indices = np.unique(pts, axis=0, return_inverse=True)
    tri, pairs = check_mesh(vertices, indices.reshape(-1, 3))
    return Model(path.stem, [], [tri], cancelled_pairs=pairs)


def transform(node):
    matrix = np.eye(4)
    if node.get("transform"):
        matrix[:, :3] = np.array(node.get("transform").split(), float).reshape(4, 3)
    if not np.isfinite(matrix).all() or abs(np.linalg.det(matrix[:3, :3])) < 1e-14:
        raise ValueError("3MFの変換行列が不正")
    return matrix


def read_3mf(path, plate=None, name=None):
    """Follow Core and Production references inside the ZIP. Never extract files."""
    units = {"micron": .001, "millimeter": 1, "centimeter": 10,
             "meter": 1000, "inch": 25.4, "foot": 304.8}
    with zipfile.ZipFile(path) as z:
        files = set(z.namelist())
        if sum(x.file_size for x in z.infolist()) > 512 * 1024**2:
            raise ValueError("3MFの展開サイズが512 MiB超")

        @lru_cache(None)
        def xml(key):
            data = z.read(key)
            if b"<!DOCTYPE" in data.upper():
                raise ValueError("DOCTYPEには非対応")
            return ET.fromstring(data)

        main = "3D/3dmodel.model"
        if "_rels/.rels" in files:
            for rel in xml("_rels/.rels"):
                if rel.get("Type", "").endswith("/3dmodel"):
                    main = unquote(rel.attrib["Target"]).lstrip("/")
                    break
        config = "Metadata/model_settings.config"
        objects, plates = {}, {}
        if config in files:
            for obj in xml(config).findall("object"):
                objects[obj.attrib["id"]] = obj
            for i, group in enumerate(xml(config).findall("plate"), 1):
                pid = int(meta(group, "plater_id", i))
                for ref in group.findall("model_instance"):
                    plates[meta(ref, "object_id"), int(meta(ref, "instance_id", 0))] = pid
        settings = "Metadata/project_settings.config"
        project = json.loads(z.read(settings)) if settings in files else {}
        nozzle = project.get("nozzle_diameter")
        if isinstance(nozzle, list):
            nozzle = max(map(float, nozzle), default=None)
        layer = project.get("layer_height")
        unit = units[xml(main).get("unit", "millimeter")]

        @lru_cache(None)
        def resources(key):
            if units[xml(key).get("unit", "millimeter")] != unit:
                raise ValueError("異なる単位を含む3MFには非対応")
            return {o.attrib["id"]: o for o in xml(key).findall("./{*}resources/{*}object")}

        @lru_cache(None)
        def mesh(key, oid):
            node = resources(key)[oid].find("{*}mesh")
            v = np.array([[p.attrib[c] for c in ("x", "y", "z")]
                          for p in node.findall("./{*}vertices/{*}vertex")], float)
            f = np.array([[p.attrib[c] for c in ("v1", "v2", "v3")]
                          for p in node.findall("./{*}triangles/{*}triangle")], np.int64)
            return check_mesh(v, f)

        def resolve(key, ref, parent, stack):
            target = next((v for k, v in ref.attrib.items() if k.endswith("}path")), "")
            if target:
                key = posixpath.normpath(posixpath.join(posixpath.dirname(key),
                                                        unquote(target))).lstrip("/")
            oid = ref.attrib["objectid"]
            if (key, oid) in stack or len(stack) >= 64:
                raise ValueError("3MFの参照が循環、または深すぎる")
            obj = resources(key)[oid]
            matrix = transform(ref) @ parent
            if obj.get("type", "model") != "model":
                raise ValueError("model以外の3MFオブジェクトには非対応")
            if obj.find("{*}mesh") is not None:
                tri, pairs = mesh(key, oid)
                yield (tri @ matrix[:3, :3] + matrix[3, :3]) * unit, pairs
            else:
                children = obj.findall("./{*}components/{*}component")
                if not children:
                    raise ValueError("3MFにメッシュなし")
                for child in children:
                    yield from resolve(key, child, matrix, stack + [(key, oid)])

        seen, groups = Counter(), {}
        for item in xml(main).findall("./{*}build/{*}item"):
            oid = item.attrib["objectid"]
            pid = plates.get((oid, seen[oid]), 1 if not plates else None)
            seen[oid] += 1
            if item.get("printable") in ("0", "false") or (plate and plate != pid):
                continue
            obj = objects.get(oid, ET.Element("object"))
            label = meta(obj, "name", resources(main).get(oid, obj).get("name") or oid)
            if name and name.casefold() not in label.casefold():
                continue
            if any(p.get("subtype", "normal_part") != "normal_part" for p in obj.findall("part")):
                raise ValueError(f"{label} に負形状またはモディファイアあり。適用後のSTLを指定")
            # Translation has no effect on a local thickness measurement.
            key = oid, transform(item)[:3, :3].tobytes(), tuple(
                v for k, v in item.attrib.items() if k.endswith("}path"))
            if key not in groups:
                try:
                    parts, pairs = zip(*resolve(main, item, np.eye(4), []))
                except ValueError as exc:
                    raise ValueError(f"{label} (ID {oid}) {exc}") from exc
                groups[key] = Model(label, [], list(parts),
                                    float(nozzle) if nozzle is not None else None,
                                    float(layer) if layer is not None else None, sum(pairs))
            if pid and pid not in groups[key].plates:
                groups[key].plates.append(pid)
        return list(groups.values())


def meta(node, key, default=None):
    return next((e.get("value") for e in node.findall("metadata") if e.get("key") == key),
                default)


def slice_mesh(tri, low, high, z):
    active = tri[(low <= z) & (high > z)]
    if not len(active):
        return None
    other = active[:, [1, 2, 0]]
    cross = (active[:, :, 2] > z) != (other[:, :, 2] > z)
    a, b = active[cross], other[cross]
    # Evaluate shared edges in the same direction, even for tiny triangles.
    swap = a[:, 2] > b[:, 2]
    a[swap], b[swap] = b[swap], a[swap]
    t = ((z - a[:, 2]) / (b[:, 2] - a[:, 2]))[:, None]
    pairs = (a[:, :2] + t * (b[:, :2] - a[:, :2])).round(7).reshape(-1, 2, 2)
    pairs = pairs[np.any(pairs[:, 0] != pairs[:, 1], axis=1)]
    if not len(pairs):
        return None
    area = shp.build_area(shp.multilinestrings(pairs))
    if area.is_empty:
        raise ValueError(f"Z={z:.5f} で閉断面を生成できない")
    return area


def section(parts, z):
    areas = [a for part in parts if (a := slice_mesh(*part, z)) is not None]
    if not areas:
        return shp.Polygon()
    merged = shp.union_all(areas, grid_size=1e-5) if len(areas) > 1 else areas[0]
    return shp.orient_polygons(shp.simplify(merged, EPS * 2))


def dot(u, v):
    return np.einsum("ij,ij->i", u, v)


@dataclass
class Strip:
    shape: shp.Polygon
    width: float
    measure: np.ndarray
    length: float


def thin_strips(area, limit):
    """Clip projections onto each boundary edge by 0 < normal distance < limit."""
    if area.is_empty:
        return []
    rings = shp.get_rings(shp.get_parts(area))
    xy, ids = shp.get_coordinates(rings, return_index=True)
    valid = (ids[1:] == ids[:-1]) & (np.linalg.norm(np.diff(xy, axis=0), axis=1) > EPS)
    a, b = xy[:-1][valid], xy[1:][valid]
    lengths = np.linalg.norm(b - a, axis=1)
    tangent = (b - a) / lengths[:, None]
    normal = np.column_stack((-tangent[:, 1], tangent[:, 0]))
    lines = shp.linestrings(np.stack((a, b), axis=1))
    i, j = shp.STRtree(lines).query(lines, predicate="dwithin", distance=limit)
    keep = (dot(tangent[i], tangent[j]) <= -math.cos(math.radians(30))) & (
        np.any(a[i] != b[j], axis=1) & np.any(b[i] != a[j], axis=1))
    i, j = i[keep], j[keep]
    if not len(i):
        return []
    t, n = tangent[i], normal[i]
    # Along source tangent, the other edge runs from right to left.
    x0, x1 = dot(b[j] - a[i], t), dot(a[j] - a[i], t)
    slope = dot(a[j] - b[j], n) / (x1 - x0)
    offset = dot(b[j] - a[i], n) - slope * x0
    lo, hi = np.maximum(0, x0), np.minimum(lengths[i], x1)
    variable = abs(slope) > 1e-10
    divisor = np.where(variable, slope, 1)
    zero, cap = (EPS - offset) / divisor, (limit - offset) / divisor
    lo = np.where(variable, np.maximum(lo, np.minimum(zero, cap)), lo)
    hi = np.where(variable, np.minimum(hi, np.maximum(zero, cap)), hi)
    d0, d1 = offset + slope * lo, offset + slope * hi
    width = np.minimum(d0, d1)
    keep = (hi - lo > EPS) & (width > 0) & (width < limit - EPS)
    if not np.any(keep):
        return []
    p, q = a[i] + t * lo[:, None], a[i] + t * hi[:, None]
    coords = np.stack((p, q, q + n * d1[:, None], p + n * d0[:, None]), axis=1)
    # Opposed edges of separate solids or across a hole must never form a wall.
    shp.prepare(area)
    found = []
    for k in np.flatnonzero(keep):
        poly = shp.Polygon(coords[k])
        if not area.covers(poly):
            inset = poly.buffer(-EPS / 4)
            if inset.is_empty or not area.covers(inset):
                continue
        pair = coords[k, [0, 3] if d0[k] <= d1[k] else [1, 2]]
        found.append((poly, float(width[k]), pair))
    if not found:
        return []
    # Connect tessellated strips along curves before measuring their extent.
    shapes = [entry[0] for entry in found]
    tree = shp.STRtree(shapes)
    regions = shp.get_parts(shp.union_all(shapes, grid_size=1e-6).buffer(EPS, quad_segs=1))
    result = []
    for region in regions:
        matches = tree.query(region, predicate="intersects")
        if len(matches):
            _, thickness, pair = min((found[k] for k in matches), key=lambda r: r[1])
            rect = shp.get_coordinates(region.minimum_rotated_rectangle)
            length = float(np.linalg.norm(np.diff(rect, axis=0), axis=1).max() - 2 * EPS)
            result.append(Strip(region, thickness, pair, length))
    return result


def point(values):
    return [round(float(v), 5) for v in values]


@dataclass
class Hit:
    strip: Strip
    index: int
    z: float
    top: float
    root: int


def group_hits(hits, step, min_height):
    # Union-find also handles splits and re-joins of thin areas in adjacent layers.
    def root(i):
        while hits[i].root != i:
            hits[i].root = hits[hits[i].root].root
            i = hits[i].root
        return i

    groups = {}
    for i, hit in enumerate(hits):
        groups.setdefault(root(i), []).append(hit)
    findings = []
    for group in groups.values():
        first, last = group[0], group[-1]
        bottom, top = first.index * step, last.top
        if top - bottom < min_height - EPS:
            continue
        best = min(group, key=lambda h: h.strip.width)
        strip = best.strip
        bounds = np.array([h.strip.shape.bounds for h in group])
        lo, hi = bounds[:, :2].min(axis=0) + EPS, bounds[:, 2:].max(axis=0) - EPS
        findings.append({
            "min_width_mm": round(strip.width, 6),
            "max_span_mm": round(max(h.strip.length for h in group), 5),
            "height_estimate_mm": round(top - bottom, 5),
            "samples": [first.index + 1, last.index + 1],
            "bounds_mm": [point((*lo, bottom)), point((*hi, top))],
            "center_mm": point((*((lo + hi) / 2), (top + bottom) / 2)),
            "measurement_mm": [point((*p, best.z)) for p in strip.measure],
        })
    return sorted(findings, key=lambda h: h["min_width_mm"])


def analyze(model, nozzle=None, limit=None, step=None, min_length=.5, min_height=.48,
            cache=None):
    nozzle = nozzle if nozzle is not None else (model.nozzle if model.nozzle is not None else .4)
    step = step if step is not None else (model.layer if model.layer is not None else .12)
    limit = limit if limit is not None else nozzle
    if not all(math.isfinite(v) and v > 0 for v in (nozzle, step, limit)):
        raise ValueError("ノズル径、閾値、断面間隔には有限の正数を指定")
    origin = np.min([p.min(axis=(0, 1)) for p in model.parts], axis=0)
    parts = []
    digest = hashlib.sha256()
    for part in model.parts:
        tri = (part - origin).round(8)
        digest.update(len(tri).to_bytes(8, "little"))
        digest.update(tri.tobytes())
        parts.append((tri, tri[:, :, 2].min(1), tri[:, :, 2].max(1)))
    size = np.max([p[0].max(axis=(0, 1)) for p in parts], axis=0)
    height = float(size[2])
    count = math.ceil(round(height / step, 6))
    if np.any(size <= EPS) or not 1 <= count <= 100000:
        raise ValueError("寸法または断面数が範囲外。単位と断面間隔を確認")
    result = dict(name=model.name, plates=model.plates, parts=len(parts),
                  origin_mm=point(origin), size_mm=point(size), nozzle_mm=nozzle,
                  limit_mm=limit, step_mm=step, section_count=count,
                  cancelled_pairs=model.cancelled_pairs)
    key = digest.digest(), limit, step, min_length, min_height
    if cache is not None and key in cache:
        result["findings"] = cache[key]
        return result, parts

    hits, previous = [], []
    occupied = False
    for index in range(count):
        top = min((index + 1) * step, height)
        z = (index * step + top) / 2
        area = section(parts, z)
        occupied |= not area.is_empty
        current = []
        for strip in thin_strips(area, limit):
            if strip.length + EPS < min_length:
                continue
            k = len(hits)
            hits.append(Hit(strip, index, z, top, k))
            current.append(k)
            for j in previous:
                if strip.shape.intersects(hits[j].strip.shape):
                    r = j
                    while hits[r].root != r:
                        r = hits[r].root
                    hits[r].root = k
        previous = current
    if not occupied:
        raise ValueError("有効な断面なし。メッシュと断面間隔を確認")
    result["findings"] = group_hits(hits, step, min_height)
    if cache is not None:
        cache[key] = result["findings"]
    return result, parts


def svg_path(geometry):
    commands = []
    for ring in shp.get_rings(shp.get_parts(geometry)):
        commands.append("M" + " ".join(f"{x:.5f},{-y:.5f}"
                                      for x, y in shp.get_coordinates(ring)) + "Z")
    return "".join(commands)


def diagram(parts, finding, limit):
    (x, y, z), (u, v, _) = finding["measurement_mm"]
    cx, cy = (x + u) / 2, (y + v) / 2
    area = section(parts, z)
    tip = shp.Point(cx, cy)
    strip = min(thin_strips(area, limit), key=lambda r: r.shape.distance(tip))
    a, b, c, d = area.bounds
    full = max(c - a, d - b) * 1.07
    left, bottom = (a + c - full) / 2, (b + d - full) / 2
    r = min(full / 2, max(3 * limit, strip.length * 1.4))
    clip = shp.box(cx - r, cy - r, cx + r, cy + r)
    detail = shp.intersection(area, clip)
    return f"""<div class="pair">
    <figure><svg viewBox="{left} {-bottom-full} {full} {full}">
    <path d="{svg_path(area)}"/>
    <circle cx="{cx}" cy="{-cy}" r="{.05*full}" fill="#ff604522"
            stroke="#e43526" stroke-width="{full*.008}"/>
    </svg><figcaption>全体 · Z {z:g} mm</figcaption></figure>
    <figure><svg viewBox="{cx-r} {-cy-r} {2*r} {2*r}">
    <path d="{svg_path(detail)}"/>
    <path d="{svg_path(strip.shape)}" fill="#ee513e"/>
    <line x1="{x}" y1="{-y}" x2="{u}" y2="{-v}" stroke="#101432" stroke-width="{r*.025}"/>
    <circle cx="{x}" cy="{-y}" r="{r*.023}"/><circle cx="{u}" cy="{-v}" r="{r*.023}"/>
    </svg><figcaption>赤が薄壁 · 黒線が測定位置</figcaption></figure></div>"""


STYLE = """
*{box-sizing:border-box}body{background:#f2f5f7;color:#132e45;margin:0 auto;
max-width:860px;padding:24px 14px;font:15px/1.6 system-ui,sans-serif;overflow-wrap:anywhere}
h1,h2,h3,p{margin:0 0 8px}h1{font-size:24px}h2{font-size:18px}h3{font-size:16px}
section{padding:18px;margin:16px 0;background:#fff;border:1px solid #dbe3e7;border-radius:14px}
article{margin-top:10px;padding-top:12px;border-top:1px solid #e5ebef}
figure{margin:0;min-width:0;text-align:center}figcaption,small{color:#536980}
.pair{display:grid;grid-template-columns:1fr 1fr;gap:10px;margin:10px 0}
svg{display:block;width:100%;background:#f3f7fb;fill:#243c54;fill-rule:evenodd;border-radius:8px}
strong{color:#b3301b}b{color:#08765b}code{font-size:14px}article{break-inside:avoid}
"""


def xyz(values):
    return "(" + ", ".join(f"{x:.3f}" for x in values) + ")"


def render(report, diagrams):
    body = ['<!doctype html><html lang="ja"><meta charset="utf-8">',
            '<meta name="viewport" content="width=device-width, initial-scale=1">',
            f'<title>Wallcheck · 薄壁検査</title><style>{STYLE}</style><body>',
            (f'<h1>検査未完了　既知の薄壁候補 {report["findings"]} 件</h1>'
             if report["errors"] else f'<h1>薄壁検査　{report["findings"]} 件</h1>'),
            f'<p>{len(report["files"])} ファイル · エラー {report["errors"]} 件</p>',
            f'<small>XY断面で対向する壁を検査。長さ {report["min_length_mm"]:g} mm 以上、'
            f'連続高さ {report["min_height_mm"]:g} mm 以上。各オブジェクトの最小XYZを原点とする。'
            '高さとZ範囲は断面間隔からの推定値。天板・底板の厚み、造形可否は判定対象外。</small>']
    for file in report["files"]:
        body.append(f'<section><h2>{html.escape(Path(file["file"]).name)}</h2>')
        if file.get("error"):
            body.append(f'<strong>検査エラー　{html.escape(file["error"])}</strong>')
        for obj in file["objects"]:
            flags = obj["findings"]
            pid = ", ".join(map(str, obj["plates"]))
            badge = f'<strong>候補 {len(flags)} 件</strong>' if flags else "<b>該当なし</b>"
            body.append(f'<article><h3>{html.escape(obj["name"])}　{badge}</h3>'
                        f'<small>{"プレート " + pid + " · " if pid else ""}'
                        f'閾値 {obj["limit_mm"]:g} mm · 断面間隔 {obj["step_mm"]:g} mm · '
                        f'{obj["section_count"]} 断面</small></article>')
            if obj["cancelled_pairs"]:
                body.append(f'<p>検査時に逆向きの重複面を {obj["cancelled_pairs"]} 組相殺</p>')
            for i, flag in enumerate(flags):
                lo, hi = flag["bounds_mm"]
                body.append(f'<article><strong>#{i+1}　最薄 {flag["min_width_mm"]:.3f} mm</strong>'
                            f'　長さ {flag["max_span_mm"]:.2f} mm · 高さ 約 {flag["height_estimate_mm"]:.2f} mm'
                            f'<br>範囲 XYZ mm　<code>{xyz(lo)} 〜 {xyz(hi)}</code>'
                            f'{diagrams.get(id(obj), {}).get(i, "")}</article>')
        body.append('</section>')
    return "\n".join(body) + "</body></html>"


def positive(value):
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError("有限の正数を指定")
    return value


def nonnegative(value):
    return 0.0 if float(value) == 0 else positive(value)


def parser():
    p = argparse.ArgumentParser(prog="wallcheck",
                                description="STL / 3MF のXY断面から薄壁を検出。単位 mm。")
    p.add_argument("paths", nargs="+", type=Path, help="ファイルまたはフォルダ。複数指定可")
    p.add_argument("--version", action="version", version="%(prog)s " + VERSION)
    p.add_argument("-r", "--recursive", action="store_true", help="サブフォルダも検査")
    p.add_argument("--nozzle", type=positive, help="ノズル径。3MF設定、未指定時 0.4")
    p.add_argument("--min-wall", "--threshold", type=positive, help="薄壁の閾値。既定はノズル径")
    p.add_argument("--step", "--layer-height", type=positive, help="断面間隔。3MF積層高さ、未指定時 0.12")
    p.add_argument("--min-length", type=nonnegative, default=.5, help="検出する最小長さ。既定 0.5")
    p.add_argument("--min-height", type=nonnegative, default=.48, help="検出する最小連続高さ。既定 0.48")
    p.add_argument("--plate", type=int, help="3MFのプレート番号（1始まり）")
    p.add_argument("--object", help="オブジェクト名の部分一致。英字の大小を区別しない")
    p.add_argument("--json", nargs="?", const="-", metavar="FILE", help="JSON出力。省略・- で標準出力")
    p.add_argument("--html", type=Path, metavar="FILE", help="断面図付きHTML出力")
    return p


def human(report):
    for file in report["files"]:
        print(file["file"])
        for obj in file["objects"]:
            plates = ",".join(map(str, obj["plates"]))
            label = obj["name"] + (f" [P{plates}]" if plates else "")
            print(f'  {label}   < {obj["limit_mm"]:g} mm   {obj["section_count"]} 断面'
                  f'   候補 {len(obj["findings"])} 件')
            if obj["cancelled_pairs"]:
                print(f'    検査時に逆向きの重複面を {obj["cancelled_pairs"]} 組相殺')
            for i, hit in enumerate(obj["findings"], 1):
                lo, hi = hit["bounds_mm"]
                print(f'    #{i} 最薄 {hit["min_width_mm"]:.3f} mm'
                      f'   長さ {hit["max_span_mm"]:.3f} mm   高さ 約 {hit["height_estimate_mm"]:.3f} mm')
                print(f'       XYZ mm {xyz(lo)} ～ {xyz(hi)}')
        if file.get("error"):
            print(f'  エラー {file["error"]}', file=sys.stderr)
    if report["errors"]:
        print("検査未完了。候補数は解析できた範囲のみ", file=sys.stderr)
    print(f'{len(report["files"])} ファイル / 薄壁候補 {report["findings"]} 件 / エラー {report["errors"]} 件')


def main(argv=None):
    if argv is None:
        for stream in (sys.stdout, sys.stderr):
            if hasattr(stream, "reconfigure") and not stream.isatty():
                stream.reconfigure(encoding="utf-8")
    p = parser()
    args = p.parse_args(argv)
    if args.plate is not None and args.plate < 1:
        p.error("プレート番号は1以上")
    files = {}
    for path in args.paths:
        if path.is_dir():
            paths = sorted(f for f in path.glob("**/*" if args.recursive else "*")
                           if f.is_file() and f.suffix.lower() in (".3mf", ".stl"))
            if not paths:
                p.error(f"対象ファイルなし {path}")
        else:
            paths = [path]
        for f in paths:
            files[f.resolve()] = f
    outputs = [o.resolve() for o in (Path(args.json) if args.json and args.json != "-" else None,
                                     args.html) if o]
    if len(set(outputs)) != len(outputs) or any(
            o in files or o.suffix.lower() in (".3mf", ".stl") for o in outputs):
        p.error("入力モデルと出力ファイルはすべて異なる名前で指定")
    report = dict(version=VERSION, min_length_mm=args.min_length, min_height_mm=args.min_height,
                  findings=0, errors=0, files=[])
    diagrams, cache = {}, {}
    for path in files.values():
        file = {"file": str(path), "objects": []}
        report["files"].append(file)
        try:
            if path.suffix.lower() == ".3mf":
                models = read_3mf(path, args.plate, args.object)
            elif path.suffix.lower() == ".stl":
                models = [read_stl(path)]
                if args.plate not in (None, 1) or (args.object and
                                                   args.object.casefold() not in path.stem.casefold()):
                    models = []
            else:
                raise ValueError("拡張子は .3mf / .stl を指定")
            if not models:
                raise ValueError("検査対象なし。プレート番号、名前、造形対象を確認")
            for model in models:
                result, parts = analyze(model, args.nozzle, args.min_wall, args.step,
                                        args.min_length, args.min_height, cache)
                file["objects"].append(result)
                report["findings"] += len(result["findings"])
                if args.html:
                    diagrams[id(result)] = {
                        i: diagram(parts, hit, result["limit_mm"])
                        for i, hit in enumerate(result["findings"][:20])}
        except (OSError, ValueError, KeyError, IndexError, TypeError, ET.ParseError,
                AttributeError, zipfile.BadZipFile, shp.errors.GEOSException, OverflowError, RuntimeError) as exc:
            file["error"] = f"{type(exc).__name__} {exc}"
            report["errors"] += 1
    report["status"] = "unknown" if report["errors"] else "review" if report["findings"] else "checked"
    report["count"] = None if report["errors"] else report["findings"]
    try:
        if args.html:
            args.html.write_text(render(report, diagrams), encoding="utf-8")
        if args.json:
            data = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)
            if args.json == "-":
                print(data)
            else:
                Path(args.json).write_text(data + "\n", encoding="utf-8")
        if args.json != "-":
            human(report)
    except OSError as exc:
        p.error(str(exc))
    return 2 if report["errors"] else int(report["findings"] > 0)


if __name__ == "__main__":
    sys.exit(main())
