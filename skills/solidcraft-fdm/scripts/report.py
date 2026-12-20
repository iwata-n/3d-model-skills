"""Per-part outside view and machine-readable results."""

import csv
from functools import lru_cache
import json
import os

from PIL import Image, ImageDraw, ImageFont
import shapely as sh


INK = "#102942"
MARKS = {"wall_fill": "#ff4081", "color_boundary": "#14e2e6", "other": "#fdbe22", "unknown": "#963bb5"}
LABELS = {"wall_fill": "輪郭と充填", "color_boundary": "色境界", "other": "その他", "unknown": "材料不明"}
# Optional user-selected local typeface. No bundled fonts.
FONT = os.environ.get("FDM_FONT")


@lru_cache
def font(size):
    return ImageFont.truetype(FONT, size) if FONT else ImageFont.load_default(size=size)


def draw_paths(image, footprint, colors, center, scale, detail=False):
    """Screen Y grows with plate Y, so the exposed face reads correctly."""
    draw = ImageDraw.Draw(image)
    w, h = image.size
    cx, cy = center

    def project(point):
        return (round(w / 2 + (point[0] - cx) * scale),
                round(h / 2 + (point[1] - cy) * scale))

    view = sh.box(cx - w / scale / 2, cy - h / scale / 2, cx + w / scale / 2, cy + h / scale / 2)
    indices = sorted(footprint.index.query(view))
    for i in indices:
        slot = footprint.paths[i].slot
        color = colors[slot - 1][:7] if slot is not None and slot <= len(colors) else "#657c90"
        fill_polygon(image, draw, footprint.strokes[i], project, color)
    if detail:
        overlay = ImageDraw.Draw(image, "RGBA")
        for i in indices:
            overlay.line([project(p) for p in footprint.paths[i].line.coords], (138, 150, 164, 140))
    return project


def fill_polygon(image, draw, polygon, project, color):
    exterior = [project(p) for p in polygon.exterior.coords]
    if not polygon.interiors:
        draw.polygon(exterior, fill=color)
        return
    mask = Image.new("L", image.size)
    pen = ImageDraw.Draw(mask)
    pen.polygon(exterior, fill=255)
    for hole in polygon.interiors:
        pen.polygon([project(p) for p in hole.coords], fill=0)
    image.paste(color, mask=mask)


def save_map(path, result, gaps, first, colors, threshold):
    canvas = Image.new("RGB", (1440, 1140), "#f6f7f6")
    d = ImageDraw.Draw(canvas)
    rows = result["gaps"]

    def text(x, y, value, size=21, color=INK, anchor="lm"):
        d.text((x, y), value, font=font(size), fill=color, anchor=anchor)

    text(44, 49, f"{result['label']}   {result['name'][:32]}", 30)
    text(1395, 49, f"Layer 1   /   {len(rows)} gaps   /   >= {threshold:g} mm²", 25, anchor="rm")
    legend = (45, 220, 470, 610) if "unknown" in result["counts"] else (45, 282, 519)
    for x, kind in zip(legend, MARKS):
        d.ellipse((x, 97, x + 17, 114), fill=MARKS[kind], outline=INK)
        name = LABELS[kind] if FONT else kind
        text(x + 28, 106, f"{name}   {result['counts'].get(kind, 0)}")
    text(786, 106, "代表箇所の拡大図   /   白線 1 mm" if FONT else "Selected details   /   white bar = 1 mm")
    d.line((44, 144, 1396, 144), fill="#afbfc9")

    view = Image.new("RGB", (700, 895), "#e4eaed")
    x0, y0, x1, y1 = sh.total_bounds(first.strokes)
    scale = min(640 / (x1 - x0), 835 / (y1 - y0))
    project = draw_paths(view, first, colors, ((x0 + x1) / 2, (y0 + y1) / 2), scale)
    canvas.paste(view, (44, 168))
    for row, gap in reversed(list(zip(rows, gaps))):
        u, v = project(gap.centroid.coords[0])
        x, y = u + 44, v + 168
        d.ellipse((x-12, y-12, x+12, y+12), fill=INK, outline=MARKS[row["kind"]], width=3)
        text(x, y, str(row["id"]), 13, "white", "mm")

    # Reserve a close-up for each type and for the largest new gap.
    selected = {next(i for i, row in enumerate(rows) if row["kind"] == k) for k in result["counts"]}
    if rows and "baseline_overlap_mm2" in rows[0]:
        selected.add(max(range(len(rows)), key=lambda i: rows[i]["area_mm2"] - rows[i]["baseline_overlap_mm2"]))
    for i, row in enumerate(rows):
        if len(selected) >= 6:
            break
        if not any(rows[j]["slots"] == row["slots"] for j in selected):
            selected.add(i)
    for i in range(len(rows)):
        if len(selected) >= 6:
            break
        selected.add(i)
    for j, i in enumerate(sorted(selected)):
        row, gap = rows[i], gaps[i]
        y = 169 + j * 151
        detail = Image.new("RGB", (236, 130), "#dfe5e9")
        a, b, c, e = gap.bounds
        scale = min(62, 209 / (c - a), 105 / (e - b))
        loc = draw_paths(detail, first, colors, ((a + c) / 2, (b + e) / 2), scale, True)
        pen = ImageDraw.Draw(detail)
        fill_polygon(detail, pen, gap, loc, MARKS[row["kind"]])
        pen.line((9, 119, 9 + scale, 119), INK, 6)
        pen.line((9, 119, 9 + scale, 119), "white", 3)
        canvas.paste(detail, (785, y))
        text(1046, y + 20, f"#{i+1}    {row['area_mm2']:.4f} mm²", 25)
        text(1046, y + 65, f"X {row['x_mm']:.2f}    Y {row['y_mm']:.2f} mm")
        text(1046, y + 106, f"L1–{len(row['remaining_mm2'])}    {row['remaining_mm2'][-1]:.5f} mm²",
             20, "#48677e")
    text(45, 1101, "外面の左下が原点。L1–N は第1〜N層に共通する空き面積。線幅からの推定値。"
         if FONT else "Outside view, lower-left origin. L1–N = uncovered across all N layers. Estimated from line widths.")
    canvas.save(path)


def write_report(out, report):
    with (out / "summary.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")
    with (out / "gaps.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        layers = [f"open_1_to_{n}_mm2" for n in range(2, report["layers"] + 1)]
        old = ["baseline_overlap_mm2"] if report["baseline"] else []
        writer.writerow(["label", "part", "id", "kind", "slots", "features", "x_mm", "y_mm",
                         "plate_x_mm", "plate_y_mm", "area_mm2", *layers, *old])
        for part in report["parts"]:
            for row in part["gaps"]:
                writer.writerow([part["label"], part["name"], row["id"], row["kind"],
                                 "|".join(map(str, row["slots"])), "|".join(row["features"]),
                                 row["x_mm"], row["y_mm"], row["plate_x_mm"], row["plate_y_mm"],
                                 row["area_mm2"], *row["remaining_mm2"][1:], *(row[k] for k in old)])
