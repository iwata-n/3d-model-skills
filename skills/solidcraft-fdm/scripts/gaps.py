"""Measure connected gaps in the union of all object extrusion footprints."""

from collections import Counter
from dataclasses import dataclass

import numpy as np
import shapely as sh


@dataclass
class Footprint:
    paths: list
    strokes: np.ndarray
    index: sh.STRtree

    @classmethod
    def build(cls, paths):
        strokes = sh.buffer([p.line for p in paths], [p.width / 2 for p in paths], quad_segs=16)
        return cls(paths, strokes, sh.STRtree(strokes))

    def gaps(self, surface):
        return surface - sh.union_all(self.strokes)

    def remaining(self, gap):
        local = self.index.query(gap, predicate="intersects")
        return gap - sh.union_all(self.strokes[local]) if len(local) else gap

    def classify(self, gap):
        # Exclude paths that only meet a neighbouring stroke at a point.
        nearby = self.index.query(gap, predicate="dwithin", distance=0.0002)
        touching = [self.paths[i] for i in nearby
                    if (gap.boundary & self.strokes[i].buffer(0.0001)).length > 0.0005]
        slots = sorted({p.slot for p in touching if p.slot is not None})
        features = {p.feature for p in touching}
        if len(slots) > 1:
            kind = "color_boundary"
        elif any(p.slot is None for p in touching):
            kind = "unknown"
        elif features & {"Inner wall", "Outer wall"} and features & {
            "Bottom surface", "Internal solid infill", "Gap infill"
        }:
            kind = "wall_fill"
        else:
            kind = "other"
        return kind, slots, sorted(features)


def components(geometry, threshold):
    return sorted((p for p in sh.get_parts(geometry) if p.area >= threshold),
                  key=lambda p: (-p.area, p.centroid.x, p.centroid.y))


def validate(parts, paths, layers):
    labels = {label for label, layer in paths if layer == 1}
    if labels != set(parts):
        raise ValueError(f"3MFと初層のラベル不一致 {sorted(parts)} / {sorted(labels)}")
    for label, part in parts.items():
        for layer in range(1, layers + 1):
            if not paths.get((label, layer)):
                raise ValueError(f"{part.name} 第{layer}層の押出経路なし。--layers を確認")
        # Reject an unrelated slice rather than reporting an entire part as missing.
        bounds = sh.total_bounds([p.line for p in paths[label, 1]])
        if max(abs(a - b) for a, b in zip(bounds, part.surface.bounds)) > 1.0:
            raise ValueError(f"{part.name} 接地面と初層の外接範囲が1 mm超ずれている。配置と3MFを確認")


def audit(part, paths, layers, threshold, baseline=None):
    first = Footprint.build(paths[part.label, 1])
    missing = first.gaps(part.surface)
    gaps = components(missing, threshold)
    remaining = gaps.copy()
    areas = [[g.area] for g in gaps]
    for layer in range(2, layers + 1):
        footprint = Footprint.build(paths[part.label, layer])
        for i, gap in enumerate(remaining):
            remaining[i] = footprint.remaining(gap)
            areas[i].append(remaining[i].area)

    result = {
        "label": part.label, "name": part.name, "count": len(gaps),
        "surface_mm2": round(part.surface.area, 5),
        "uncovered_mm2_before_filter": round(missing.area, 5),
        "gaps": [],
    }
    if baseline is not None:
        old = Footprint.build(baseline[part.label, 1]).gaps(part.surface)
        result["baseline_count"] = len(components(old, threshold))
        result["baseline_uncovered_mm2_before_filter"] = round(old.area, 5)
        result["added_mm2_before_filter"] = round((missing - old).area, 5)
        result["filled_mm2_before_filter"] = round((old - missing).area, 5)
    for i, gap in enumerate(gaps):
        kind, slots, features = first.classify(gap)
        x, y = gap.centroid.coords[0]
        row = {
            "id": i + 1, "kind": kind, "slots": slots, "features": features,
            "x_mm": round(x - part.left, 3), "y_mm": round(part.top - y, 3),
            "plate_x_mm": round(x, 3), "plate_y_mm": round(y, 3),
            "area_mm2": round(gap.area, 5),
            "remaining_mm2": [round(a, 5) for a in areas[i]],
        }
        if baseline is not None:
            row["baseline_overlap_mm2"] = round((gap & old).area, 5)
        result["gaps"].append(row)
    result["counts"] = dict(Counter(row["kind"] for row in result["gaps"]))
    return result, gaps, first
