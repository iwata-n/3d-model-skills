"""Detect first-layer coverage gaps in Bambu Studio projects."""

import argparse
import math
from pathlib import Path
import sys
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

from shapely.errors import GEOSException

from bambu import load_gcode, read_plate
from slice_report import VERIFIED_STUDIO_VERSIONS
from gaps import audit, validate
from report import LABELS, save_map, write_report


def arguments(argv):
    parser = argparse.ArgumentParser(description="Bambu Studioの初層で押出線が覆わない箇所を抽出")
    parser.add_argument("project", type=Path, help="造形用3MF")
    parser.add_argument("--plate", type=int, default=1, help="プレート番号 (既定 1)")
    parser.add_argument("--layers", type=int, default=4, help="初層から追跡する層数 (既定 4)")
    parser.add_argument("--min-area", type=float, default=0.05, help="1か所の最小面積 mm² (既定 0.05)")
    parser.add_argument("--gcode", type=Path, required=True, help="対象3MFからスライス済みのplate_N.gcode")
    parser.add_argument("--baseline", type=Path, help="同形状・同配置の旧版G-code")
    parser.add_argument("--out", type=Path, help="出力先 (既定 build/first-layer-gaps/<名前>-p<番号>)")
    parser.add_argument("--fail-on-gaps", action="store_true", help="候補ありで終了コード1")
    args = parser.parse_args(argv)
    if args.plate < 1 or args.layers < 1:
        parser.error("--plate と --layers は1以上")
    if not math.isfinite(args.min_area) or args.min_area <= 0:
        parser.error("--min-area は正の有限値")
    if args.out is None:
        args.out = Path("build/first-layer-gaps") / f"{args.project.stem}-p{args.plate}"
    return args


def validate_version(path, missing):
    with path.open(encoding="utf-8-sig") as stream:
        for raw in stream:
            line = raw.strip()
            if line.startswith("; BambuStudio "):
                if line.split()[2] in VERIFIED_STUDIO_VERSIONS:
                    return
                break
            if line == "; CHANGE_LAYER":
                break
    missing.append("未検証のStudio版または版情報なし")


def run(args):
    parts, colors = read_plate(args.project, args.plate)
    missing = []
    validate_version(args.gcode, missing)
    paths = load_gcode(args.gcode, args.layers, missing=missing, material_count=len(colors))
    validate(parts, paths, args.layers)
    baseline = None
    if args.baseline:
        old_missing = []
        validate_version(args.baseline, old_missing)
        baseline = load_gcode(args.baseline, 1, missing=old_missing, material_count=len(colors))
        missing.extend(f"baseline: {reason}" for reason in old_missing)
        validate(parts, baseline, 1)

    for reason in missing:
        print(f"検査未完了   {reason}", file=sys.stderr)
    report = {
        "project": args.project.name, "plate": args.plate, "layers": args.layers,
        "gcode": args.gcode.name,
        "baseline": args.baseline.name if args.baseline else None,
        "min_area_mm2": args.min_area, "filament_colors": colors, "warnings": [],
        "parts": [],
    }
    args.out.mkdir(parents=True, exist_ok=False)
    total = 0
    for part in parts.values():
        result, gaps, first = audit(part, paths, args.layers, args.min_area, baseline)
        result["map"] = f"part-{part.label}.png"
        save_map(args.out / result["map"], result, gaps, first, colors, args.min_area)
        report["parts"].append(result)
        total += len(gaps)
        counts = "、".join(f"{LABELS[k]} {n}" for k, n in result["counts"].items())
        print(f"{part.label} {part.name}   {len(gaps)}か所   {counts}")
        if gaps:
            print(f"  最大 {gaps[0].area:.5f} mm²   第1〜{args.layers}層共通の空き "
                  f"{sum(g['remaining_mm2'][-1] for g in result['gaps']):.5f} mm²")
    report["total"] = total
    report["missing"] = missing
    report["status"] = "unknown" if missing else "review" if total else "checked"
    write_report(args.out, report)
    print(f"初層の推定隙間 {total}か所 (各{args.min_area:g} mm²以上)   {args.out}")
    if missing:
        return 2
    return int(args.fail_on_gaps and total > 0)


def main(argv=None):
    args = arguments(argv)
    try:
        return run(args)
    except (OSError, ValueError, KeyError, IndexError, BadZipFile, ParseError,
            GEOSException, TypeError, AttributeError, OverflowError, RuntimeError) as error:
        print(f"検査未完了   {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    # Windows pipes can default to CP932, which cannot encode mm².
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
    sys.exit(main())
