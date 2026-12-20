"""Read-only checks in plate XY (mm), using the actual extrusion order."""
from collections import Counter, defaultdict
import math

import numpy as np
import shapely as sh
from shapely.ops import substring

from paths import BRIDGE, EPS, MODEL, SOLID, SUPPORT, WALL, number
from metrics import capture, items, positive_int, result, yesno
from wallcheck import slice_mesh


def rectangle(box):
    x, y, r, t = [number(v) for v in box]
    if r <= x or t <= y:
        raise ValueError("XY範囲不正")
    return sh.box(x, y, r, t)


def polygon(coords):
    area = sh.Polygon(coords)
    if not area.is_valid or not area.area:
        raise ValueError("領域不正")
    return area


def profile_area(points):
    return polygon([[number(c) for c in p.split("x")] for p in points])


def printable(job):
    area = profile_area(job.values("printable_area"))
    if job.values("bed_exclude_area"):
        area = area - profile_area(job.values("bed_exclude_area"))
    return area


def placement(job, config, parts, spec):
    problems, missing = [], []
    name = job.settings["printer_model"]
    bed = job.settings["curr_bed_type"]
    diam, materials = job.values("nozzle_diameter", float), job.values("filament_ids")
    if not name or not bed or not materials or not diam or min(diam) <= 0:
        raise ValueError("機種・ベッド・径・材料不足")
    height = number(job.settings["printable_height"], EPS)
    area = printable(job)
    hardware = spec.get("hardware")
    if not hardware:
        missing.append("実機装着条件なし")
    else:
        with capture(missing, "実機機種・プレート"):
            if hardware["printer_model"] != name or hardware["bed"] != bed:
                problems.append("実機機種またはプレートと不一致")
    if hardware and name == "Bambu Lab A1 mini":
        count = len({m.slot for m in job.moves() if m.slot is not None})
        with capture(missing, "AMS Lite"):
            if count > 1 and not yesno(hardware.get("ams_lite", False)):
                missing.append("A1 miniの手動交換または給材装置を確認")
            elif count > 4:
                problems.append("AMS Liteの自動給材4経路を超過。手動交換を確認")
    if sorted(map(float, config["nozzle_diameter"])) != sorted(diam):
        problems.append("3MFと出力の径不一致")
    routes = {(m.slot, m.nozzle) for m in job.moves()}
    if any(None in r for r in routes):
        missing.append("材料または工具ID不明")
    limits = {}
    used_materials = {slot for slot, _ in routes if slot is not None}
    if hardware:
        for i in sorted(used_materials):
            with capture(missing, f"材料{i}の実機銘柄ID・色"):
                loaded = hardware["loaded"][str(i)]
                if (loaded["id"] != materials[i-1] or
                        loaded["color"].lower() != job.values("filament_colour")[i-1].lower()):
                    problems.append(f"材料{i}の銘柄IDまたは色不一致")
    for slot, nozzle in sorted(r for r in routes if None not in r):
        if slot > len(materials):
            missing.append(f"材料{slot}の設定不明")
            continue
        if not hardware:
            continue
        with capture(missing, f"工具{nozzle} 材料{slot}"):
            tool = hardware["tools"].get(str(nozzle))
            if not tool or slot not in tool["materials"]:
                problems.append(f"工具{nozzle}に材料{slot}の給材経路なし")
                continue
            if number(tool["diameter"], EPS) not in diam:
                problems.append(f"工具{nozzle}の径が不一致")
            limits[nozzle] = (area.intersection(polygon(tool["area"])) if "area" in tool else area,
                              min(height, number(tool.get("height", height), EPS)))
    moves = list(job.moves())
    outlines = sh.buffer([m.line for m in moves], [m.width/2 for m in moves])
    masks = np.array([m.nozzle for m in moves], dtype=object)
    for nozzle in {m.nozzle for m in moves}:
        idx = np.flatnonzero(masks == nozzle)
        allowed, high = limits.get(nozzle, (area, height))
        sh.prepare(allowed)
        zs = np.array([moves[i].command_z if moves[i].command_z is not None else moves[i].z
                       for i in idx])
        outside = ~sh.covers(allowed, outlines[idx]) | (zs > high+EPS) | (zs < -EPS)
        if np.any(outside):
            problems.append(dict(reason="造形範囲外", commands=int(outside.sum()),
                                 **moves[idx[outside][0]].where()))
    if not parts:
        missing.append("3MF配置未照合")
    return result(dict(machine=name, bed=bed, diameters=diam, bounds_mm=sh.total_bounds(outlines).tolist(),
                       labels={k: v.name for k, v in parts.items()},
                       output_routes=sorted([list(r) for r in routes], key=str),
                       project_map=config.get("filament_nozzle_map"),
                       output_map=job.values("filament_nozzle_map", int),
                       material_ids=materials, colors=job.values("filament_colour")), problems, missing)


def intervals(values):
    merged = []
    for a, b in sorted(values):
        if merged and a <= merged[-1][1] + EPS:
            merged[-1][1] = max(b, merged[-1][1])
        elif b-a > EPS:
            merged.append([a, b])
    return merged


def runs(moves):
    """Merge consecutive collinear commands, preserving turns and travel boundaries."""
    start = end = head = None
    for m in moves:
        if m.feature not in MODEL:
            if head:
                yield head, sh.LineString([start, end])
                head = None
            continue
        xy = m.line.coords
        if (head and not m.interrupted and end == xy[0] and len(xy) == 2 and
                (head.label, head.slot, head.feature) == (m.label, m.slot, m.feature)):
            dx, dy = end[0]-start[0], end[1]-start[1]
            a, b = xy[-1][0]-end[0], xy[-1][1]-end[1]
            if dx*a+dy*b > 0 and abs(dx*b-dy*a) <= EPS*math.hypot(dx, dy):
                end = xy[-1]
                continue
        if head:
            yield head, sh.LineString([start, end])
            head = None
        if len(xy) != 2:
            yield m, m.line
        else:
            head, start, end = m, xy[0], xy[-1]
    if head:
        yield head, sh.LineString([start, end])


def span_lengths(line, strokes):
    """Project non-zero intersections to arc length; a point touch is not an anchor."""
    pts = sh.get_parts(sh.intersection(line, strokes))
    segs = pts[sh.get_type_id(pts) == 1]
    if not len(segs):
        yield 0., line.length, 0., 0.
        return
    s = sh.line_locate_point(line, sh.get_point(segs, 0))
    t = sh.line_locate_point(line, sh.get_point(segs, -1))
    anchors = intervals(zip(np.minimum(s, t), np.maximum(s, t)))
    a = left = 0.
    for b, c in anchors + [[line.length, line.length]]:
        if b-a > EPS:
            yield a, b, left, c-b
        left, a = c-b, c


def zones_for(job, specs, missing):
    zones = []
    labels = {m.label for m in job.moves() if m.label is not None}
    for i, s in enumerate(items(specs, missing, "禁止領域"), 1):
        with capture(missing, f"禁止領域{i}"):
            lo, hi = [positive_int(n) for n in s["layers"]]
            if hi < lo or hi > len(job.layers):
                raise ValueError("指定層なし")
            box, label = rectangle(s["box"]), s.get("label")
            zones.append((lo, hi, box, label))
            if label is not None and positive_int(label) not in labels:
                raise ValueError("指定部品なし")
            # Support paths have no reliable object label. Never suppress a hit
            # in a hole simply because there is no model stroke inside it.
            if not any((m.feature in SUPPORT or m.feature in MODEL and label in (None, m.label))
                       and box.intersects(m.line.buffer(m.width/2))
                       for n in range(lo, hi+1) for m in job.layers[n]):
                raise ValueError("指定領域に部品・支持経路なし。座標・層・ラベルを確認")
    return zones


def hits(zones, m, path, missing=None):
    found = False
    for lo, hi, box, label in zones:
        if not lo <= m.layer <= hi or (m.feature not in SUPPORT and label not in (None, m.label)):
            continue
        if box.intersects(path):
            found = True
            if m.feature in SUPPORT and label is not None and missing is not None:
                missing.append(f"支持と指定部品{label}の対応は目視確認")
    return found


def bridges(job, spec):
    spans, findings, missing = [], [], []
    zones = zones_for(job, spec.get("no_bridge", []), missing)
    limit = None
    with capture(missing, "橋上限"):
        if "max_span_mm" in spec:
            limit = number(spec["max_span_mm"], 0)
    classes = Counter()
    for n, moves in job.layers.items():
        if zones:
            for m in moves:
                if m.feature in SUPPORT | BRIDGE and hits(zones, m, m.line.buffer(m.width/2), missing):
                    findings.append(dict(reason="禁止領域に橋または支持", **m.where()))
        if n == 1:
            if any(m.feature in BRIDGE for m in moves):
                missing.append("第1層の橋は直下層なし")
            continue
        if n not in job.heights or n-1 not in job.heights:
            missing.append(f"第{n}層または直下層の高さなし")
            continue
        z, h = job.heights[n]
        if abs(z-h-job.heights[n-1][0]) > 1e-4:
            missing.append(f"第{n}層の接触高さ不明")
            continue
        prev = [m for m in job.layers[n-1] if m.feature in MODEL | SUPPORT]
        strokes = sh.buffer([m.line for m in prev], [m.width/2 for m in prev])
        tree = sh.STRtree(strokes)
        scans = [(m, l) for m, l in runs(moves) if m.feature in BRIDGE | WALL or m.start
                 or (zones and hits(zones, m, l))]
        if not scans:
            continue
        lines = np.array([line for _, line in scans])
        covered = tree.query(lines, predicate="covered_by")[0]
        current = sh.STRtree([m.line for m in moves])
        for i in np.setdiff1d(np.arange(len(lines)), covered):
            m, line = scans[i]
            if line.is_closed or not line.is_simple:
                missing.append(f"行{m.row}の閉曲線または自己交差")
                continue
            neighbours = tree.query(line, predicate="intersects")
            for a, b, left, right in span_lengths(line, strokes[neighbours]):
                kind = "bridge" if left and right else "cantilever" if left or right else "unanchored"
                classes[kind] += 1
                p, q = line.interpolate(a), line.interpolate(b)
                gap = substring(line, a, b)
                band = gap.buffer(m.width/2, cap_style="flat")
                nearby = tree.query(band, predicate="intersects")
                partial = bool(np.any(sh.area(sh.intersection(band, strokes[nearby])) > EPS**2))
                adjacent = any(moves[k].row < m.row and moves[k].feature in MODEL
                               for k in current.query(band, predicate="intersects"))
                entry = dict(**m.where(), kind=kind, length_mm=b-a, anchors_mm=[left, right],
                             start_mm=list(p.coords[0]), end_mm=list(q.coords[0]),
                             chord_deg=math.degrees(math.atan2(q.y-p.y, q.x-p.x)),
                             support_nearby=any(prev[k].feature in SUPPORT for k in nearby),
                             run_start=m.start, partial_overlap=partial, earlier_line_nearby=adjacent)
                spans.append(entry)
                if (kind == "bridge" and limit is not None and b-a > limit+EPS) or (
                        zones and hits(zones, m, gap)):
                    findings.append(entry)
    spans.sort(key=lambda s: -s["length_mm"])
    return result(dict(by_kind=dict(classes), spans=spans,
                       max_by_kind_mm={k: next(s["length_mm"] for s in spans if s["kind"] == k)
                                       for k in classes},
                       bridge_commands=sum(m.feature in BRIDGE for m in job.moves())),
                  findings, missing, measured=not zones and limit is None)


def mesh_parts(sections, label):
    for slot, tri in sections[label]:
        yield slot, (tri, tri[:, :, 2].min(axis=1), tri[:, :, 2].max(axis=1))


def color_regions(label, n, z, slot, areas, paths, minimum, continuous, data, findings):
    selected = [m for m in paths if m.slot == slot]
    lines = np.array([m.line for m in selected], dtype=object)
    strokes = sh.buffer(lines, [m.width/2 for m in selected])
    index = sh.STRtree(strokes)
    for part in sh.get_parts(sh.union_all(areas)):
        ids = index.query(part, predicate="intersects")
        fill = part.intersection(sh.union_all(strokes[ids]))
        fraction = fill.area / part.area
        pieces = sum(shape.area > 0 for shape in sh.get_parts(fill))
        # A line along the boundary alone doesn't establish an interior centerline.
        clipped = sh.intersection(part, lines[ids])
        center = bool(np.any(sh.length(sh.difference(clipped, part.boundary)) > EPS))
        row = dict(label=label, layer=n, z_mm=z, material=slot, box=list(part.bounds),
                   area_mm2=part.area, fraction=fraction, pieces=pieces, center=center,
                   boundary_only=not center and bool(np.any(sh.length(clipped) > EPS)))
        data.append(row)
        if not center or not pieces or fraction+EPS < minimum or (continuous and pieces > 1):
            findings.append(row)


def artwork(job, sections, specs):
    if not specs:
        raise ValueError("色領域未指定")
    data, findings, missing = [], [], []
    for idx, spec in enumerate(specs, 1):
        with capture(missing, f"色領域{idx}"):
            label = positive_int(spec["label"])
            materials = set()
            for slot in items(spec.get("materials"), missing, "材料"):
                with capture(missing, f"{label} 材料"):
                    materials.add(positive_int(slot))
            if not materials or not spec["layers"]:
                raise ValueError("色または層未指定")
            minimum, continuous = 0., False
            with capture(missing, "最低被覆率"):
                limit = number(spec.get("min_fraction", 0), 0)
                if limit > 1:
                    raise ValueError("被覆率は0〜1")
                minimum = limit
            with capture(missing, "連続性"):
                continuous = yesno(spec.get("continuous", False))
            meshes = defaultdict(list)
            for slot, mesh in mesh_parts(sections, label):
                if not slot or int(slot) < 1:
                    missing.append(f"{label} 色塗りまたはパーツ割当の解決不可")
                    continue
                meshes[int(slot)].append(mesh)
            holes = items(spec.get("openings", []), missing, "抜き")
            for n in items(spec["layers"], missing, "層"):
                with capture(missing, f"{label} 第{n}層"):
                    z, h = job.heights[positive_int(n)]
                    paths = [m for m in job.layers[n] if m.label == label]
                    if not paths or any(m.slot is None for m in paths):
                        raise ValueError("部品または材料IDなし")
                    sections_at_z = {}
                    for i in sorted(materials | (set(meshes) if holes else set())):
                        with capture(missing, f"{label} 第{n}層 材料{i}"):
                            areas = [a for tri in meshes[i] if (a := slice_mesh(*tri, z-h/2)) is not None]
                            sections_at_z[i] = areas
                            if i not in materials:
                                continue
                            if not areas:
                                raise ValueError("基準断面なし")
                            color_regions(label, n, z, i, areas, paths, minimum, continuous, data, findings)
                    if not holes:
                        continue
                    section = sh.union_all([a for areas in sections_at_z.values() for a in areas])
                    # Cover intended through-holes but exclude empty space outside the outline.
                    exterior = sh.union_all([sh.Polygon(p.exterior) for p in sh.get_parts(section)])
                    fill = sh.union_all(sh.buffer([m.line for m in paths], [m.width/2 for m in paths]))
                    for i, hole in enumerate(holes, 1):
                        with capture(missing, f"{label} 第{n}層 抜き{i}"):
                            area = polygon(hole)
                            if (("printable_area" in job.settings and not printable(job).covers(area))
                                    or not exterior.covers(area)):
                                raise ValueError("造形台または部品外形の範囲外")
                            blocked = area.intersection(fill).area / area.area
                            row = dict(label=label, layer=n, opening=hole, blocked_fraction=blocked)
                            data.append(row)
                            if blocked >= 1-EPS:
                                findings.append(row)
    return result(data, findings, missing)


def thickness(job, specs, sections=None):
    if not specs:
        raise ValueError("測点なし")
    data, findings, missing = [], [], []
    cache, outlines = {}, {}
    for idx, s in enumerate(specs, 1):
        with capture(missing, f"測点{idx}"):
            label = positive_int(s["label"])
            x, y = [number(v) for v in s["xy"]]
            p = sh.Point(x, y)
            origin = number(s["surface_z"], 0)
            direction = {"up": 1, "down": -1}[s["direction"]]
            if label not in cache:
                moves = [m for m in job.moves() if m.label == label]
                if not moves:
                    raise ValueError(f"{label} 部品なし")
                cache[label] = moves, np.array([m.line for m in moves]), np.array([m.width/2 for m in moves])
            moves, lines, radii = cache[label]
            if "printable_area" in job.settings and not printable(job).covers(p):
                raise ValueError("造形台範囲外")
            # Test the material side of the reference plane. Missing strokes
            # within the intended 3MF section are a real zero, not a bad point.
            key = label, origin, direction
            if key not in outlines:
                z = origin + direction*1e-5
                if sections is not None:
                    outlines[key] = sh.union_all([a for _, tri in mesh_parts(sections, label)
                                                  if (a := slice_mesh(*tri, z)) is not None])
                else:
                    cross = [m for m in moves if m.z-m.height < z < m.z]
                    if not cross:
                        raise ValueError("部品または基準面が範囲外")
                    outlines[key] = sh.box(*sh.total_bounds(sh.buffer([m.line for m in cross],
                                                                      [m.width/2 for m in cross])))
            if not outlines[key].covers(p):
                raise ValueError(f"{label} 部品断面または基準面の範囲外")
            spans, other = [], defaultdict(set)
            for i in np.flatnonzero(sh.distance(lines, p) <= radii):
                m = moves[i]
                if m.feature in SOLID:
                    spans.append((m.z-m.height, m.z))
                else:
                    other[m.feature].add(m.layer)
            merged = intervals(spans)
            length = max([0.] + [max(direction*(z-origin) for z in (a, b)) for a, b in merged
                                  if a-EPS <= origin <= b+EPS])
            row = dict(**s, solid_mm=length, intervals_mm=merged,
                       other_layers={k: sorted(v) for k, v in other.items()})
            data.append(row)
            if length+EPS < number(s["min_mm"], EPS):
                findings.append(row)
    return result(data, findings, missing)


def finishes(job, spec):
    missing = []
    zones = zones_for(job, spec.get("avoid", []), missing)
    starts, supports, findings = [], [], []
    for m in job.moves():
        if m.feature in SUPPORT:
            path = m.line.buffer(m.width/2)
            supports.append(dict(**m.where(), box=list(path.bounds)))
        elif m.start and m.feature == "Outer wall":
            path = sh.Point(m.line.coords[0])
            starts.append(m.where())
        else:
            continue
        if hits(zones, m, path, missing):
            findings.append(m.where())
    return result(dict(outer_starts=starts, supports=supports), findings, missing, measured=not zones)
