"""Audit an existing Bambu Studio plate and/or measured evidence without modifying it."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from xml.etree.ElementTree import ParseError
from zipfile import ZipFile, BadZipFile

from shapely.errors import GEOSException

SCRIPTS = Path(__file__).resolve().parent
from bambu import check_archive, load_gcode, read_plate
from gaps import validate
import geometry
import metrics
from metrics import result, positive_int
from paths import parse, number, tool_capacity, EPS
from slice_report import indexed_plates, summarize

ERRORS = (OSError, ValueError, KeyError, IndexError, TypeError, AttributeError, ArithmeticError, RuntimeError,
          BadZipFile, ParseError, GEOSException, subprocess.SubprocessError)
CHECKS = [f"{i:02d}" for i in range(1, 13)]
FIELDS = {
    "01": {"hardware"}, "02": {"layers", "min_area_mm2"}, "03": {"no_bridge", "max_span_mm"},
    "04": {"require_tower", "required_materials"}, "05": {"hole_mm", "shaft_mm", "hole_error_mm",
        "shaft_error_mm", "round_coaxial", "required_mm"},
    "06": {"direction", "load_N", "required_N", "cycles", "required_cycles", "cracked", "set_mm",
           "max_set_mm"},
    "07": {"lift_mm", "max_lift_mm", "positions", "required_positions"},
    "08": {"label", "materials", "layers", "min_fraction", "continuous", "openings"},
    "09": {"label", "xy", "surface_z", "direction", "min_mm"},
    "10": {"avoid"}, "11": {"layer_seconds"}, "12": {"same_material", "comparable", "before", "after"}
}


def read_json(path):
    def reject(value):
        raise ValueError(f"非有限値 {value}")
    return json.loads(path.read_text(encoding="utf-8-sig"), parse_constant=reject)


def select_plate(document, plate_id, missing=None):
    plates = indexed_plates(document)
    if plate_id not in plates:
        raise ValueError(f"プレート{plate_id}がJSONにない")
    for i, plate in plates.items():
        try:
            summarize(dict(document, sliced_plates=[plate]))
        except ERRORS as e:
            if missing is None:
                raise
            missing.append(f"結果一式のプレート{i} 未完了 {e}")
    return plates[plate_id]


def match(job, config, parts, plate, document=None):
    for k in ("printer_model", "curr_bed_type", "printer_settings_id", "print_settings_id"):
        if job.settings[k] != config[k]:
            raise ValueError(f"3MFと経路の{k}不一致")
    for k in ("initial_layer_print_height", "layer_height", "printable_height", "wall_loops",
              "sparse_infill_density"):
        if (k in ("wall_loops", "sparse_infill_density")
                and all(k not in fields for fields in (config, job.settings, document or {}))):
            continue
        low = 0 if k in ("wall_loops", "sparse_infill_density") else EPS
        actual = number(job.settings[k].removesuffix("%"), low)
        if abs(number(str(config[k]).removesuffix("%"), low) - actual) > EPS:
            raise ValueError(f"3MFと経路の{k}不一致")
        if document is not None and k in ("layer_height", "wall_loops", "sparse_infill_density"):
            if abs(number(document[k], 0) - actual) > EPS:
                raise ValueError(f"経路とJSONの{k}不一致")
    if ([number(v, EPS) for v in config["nozzle_diameter"]]
            != job.values("nozzle_diameter", lambda v: number(v, EPS))):
        raise ValueError("3MFと経路のノズル径不一致")
    for key in ("extruder_nozzle_count", "extruder_max_nozzle_count", "filament_map"):
        if key in config and list(map(int, config[key])) != job.values(key, int):
            raise ValueError(f"3MFと経路の{key}不一致")
    # A slicer can reassign tools per plate. Validate project IDs against the
    # hardware envelope, never require the project and output orders to agree.
    limit = tool_capacity(job)
    if limit is not None and any(not 0 <= int(n) < limit for n in config.get("filament_nozzle_map", [])):
        raise ValueError("3MFの工具番号が機種・構成範囲外")
    if job.values("filament_settings_id", lambda s: s.strip('"')) != config["filament_settings_id"]:
        raise ValueError("材料プロファイル不一致")
    for k in ("filament_ids", "filament_colour", "printable_area", "bed_exclude_area"):
        if job.values(k) != config[k]:
            raise ValueError(f"3MFと経路の{k}不一致")
    if job.settings.get("raft_layers") != "0":
        raise ValueError("ラフトまたはラフト設定不明")
    for key in ("wall_filament", "solid_infill_filament", "sparse_infill_filament"):
        if job.settings.get(key, "0") != "0":
            job.issue("material", f"{key} の経路別上書き未解決")
    first = defaultdict(list)
    for m in job.layers[1]:
        if m.label is not None:
            first[m.label, 1].append(m)
    validate(parts, first, 1)
    actual_materials = defaultdict(set)
    for m in job.moves():
        if m.label is not None:
            actual_materials[m.label].add(m.slot)
    if set(actual_materials) != set(parts):
        raise ValueError("途中層の部品ラベル不一致")
    for label, part in parts.items():
        if part.materials is None:
            job.issue("material", f"{label} 材料指定・上書き未解決")
        elif actual_materials[label] != part.materials:
            job.issue("material", f"{label} 部品の3MF指定材料と押出材料不一致")
    if sorted(o["name"] for o in plate["objects"]) != sorted(p.name for p in parts.values()):
        raise ValueError("3MFとJSONの部品名不一致")
    if not job.weights:
        raise ValueError("経路に材料質量なし")
    by_id = {f["id"]: f for f in plate["filaments"]}
    if len(by_id) != len(plate["filaments"]) or any(type(i) is not int or i < 1 for i in by_id):
        raise ValueError("材料ID不正・重複")
    for i in set(by_id) | set(range(1, len(job.weights)+1)):
        # Studio rounds G-code header weights to 0.01 g.
        grams = job.weights[i-1] if i <= len(job.weights) else 0
        f = by_id.get(i, {})
        if f and f.get("total_used_g") is None:
            job.issue("material", f"材料{i}のJSON質量なし")
        elif abs(grams-f.get("total_used_g", 0)) > .005001:
            raise ValueError(f"材料{i}の経路とJSON質量が不一致")
        if f and f["filament_id"] != config["filament_ids"][i-1]:
            raise ValueError(f"材料{i}のID不一致")
    used = {m.slot for m in job.moves()}
    expected = {i for i, f in by_id.items() if (f.get("total_used_g") or 0) > 0}
    unknown = {i for i, f in by_id.items() if f.get("total_used_g") is None}
    if None not in used and not expected <= used <= expected | unknown:
        raise ValueError("経路とJSON使用材料の不一致")


def first_layer(args, spec, job=None):
    out = args.out / "first-layer"
    cmd = [sys.executable, "-B", str(SCRIPTS / "first_layer.py"), str(args.project),
           "--plate", str(args.plate), "--gcode", str(args.gcode), "--fail-on-gaps",
           "--layers", str(positive_int(spec.get("layers", 4))), "--out", str(out),
           "--min-area", str(number(spec.get("min_area_mm2", .05), EPS))]
    if args.baseline:
        if args.baseline.suffix.lower() != ".gcode":
            raise ValueError("比較元は同配置・同接地面を確認した.gcodeのみ")
        cmd += ["--baseline", str(args.baseline)]
    proc = subprocess.run(cmd, capture_output=True, encoding="utf8", errors="replace")
    summary = out / "summary.json"
    if proc.returncode not in {0, 1} and not (proc.returncode == 2 and summary.is_file()):
        raise ValueError(proc.stderr.strip() or "初層検査失敗")
    report = read_json(summary)
    missing = report.get("missing", [])
    if proc.returncode == 2 and (report.get("status") != "unknown" or not missing):
        raise ValueError(proc.stderr.strip() or "初層検査失敗")
    if job is not None:
        layers = report["layers"]
        observed = load_gcode(args.gcode, layers, missing=missing)
        expected = defaultdict(list)
        for n in range(1, layers+1):
            for m in job.layers[n]:
                if m.label is not None:
                    expected[m.label, n].append(m)
        for label, n in observed.keys() | expected.keys():
            a, b = observed[label, n], expected[label, n]
            if len(a) != len(b) or any((p.slot, p.feature, p.width, p.line) !=
                                      (q.slot, q.feature, q.width, q.line) for p, q in zip(a, b)):
                missing.append(f"{label} 第{n}層で初層検査と全層検査の経路不一致")
    return result(dict(summary="first-layer/summary.json", layers=report["layers"],
                       threshold_mm2=report["min_area_mm2"], total=report["total"]),
                  [dict(label=p["label"], **g) for p in report["parts"] for g in p["gaps"]], missing)


def annotation_issues(job, key, spec):
    for n, fields in job.uncertain.items():
        if key == "02" and n > spec.get("layers", 4):
            continue
        if key == "08" and not any(isinstance(s, dict) and isinstance(s.get("layers"), list)
                                    and n in s["layers"] for s in spec):
            continue
        for field in sorted(fields):
            if (key in {"02", "03", "08", "09", "10"} or key == "01" and field == "LINE_WIDTH"):
                yield f"第{n}層の{field}継承未確認"


def audit(args):
    spec, sections, parts, config, files = {}, {}, {}, {}, {}
    job = plate = None
    setup_errors = []
    checks = {}
    if args.spec:
        spec = read_json(args.spec)
        if not isinstance(spec, dict) or set(spec) - set(CHECKS) - {"context"}:
            raise ValueError("specは01〜12・contextをキーとするJSON")
    for key in ("project", "gcode", "result", "baseline", "spec"):
        path = getattr(args, key)
        if path and path.is_file():
            with path.open("rb") as fp:
                files[key] = dict(path=path.name, sha256=hashlib.file_digest(fp, "sha256").hexdigest())
    if set(args.checks) - {"05", "06", "07"}:
        try:
            if not args.result:
                raise ValueError("result.jsonなし")
            document = read_json(args.result)
            plate = select_plate(document, args.plate, setup_errors)
            if not args.gcode or not args.project:
                raise ValueError("3MFまたは同時生成G-codeなし")
            with args.gcode.open(encoding="utf-8-sig") as stream:
                parsed = parse(stream)
            with ZipFile(args.project) as archive:
                check_archive(archive)
                config = json.loads(archive.read("Metadata/project_settings.config"))
            plate_ids = set()
            parts, _ = read_plate(args.project, args.plate, plate_ids=plate_ids,
                                  sections=sections if {"08", "09"}.intersection(args.checks) else None)
            if document["plate_index"] == 0 and set(indexed_plates(document)) != plate_ids:
                setup_errors.append("全体出力の3MFとJSONのプレートID一式が不一致")
            match(parsed, config, parts, plate, document)
            job = parsed
        except ERRORS as e:
            setup_errors.append(str(e))
    for key in args.checks:
        s = spec.get(key, {})
        try:
            if key in ("08", "09") and not isinstance(s, list):
                raise ValueError("対象を配列で指定")
            invalid = [f"{key} 条件{i} 名前または書式を確認"
                       for i, group in enumerate(s if key in ("08", "09") else [s], 1)
                       if not isinstance(group, dict) or set(group)-FIELDS[key]]
            if key == "05":
                record = metrics.fit(s)
            elif key == "06":
                record = metrics.load_test(s)
            elif key == "07":
                record = metrics.adhesion(s, parts)
            elif key == "04" and plate:
                record = metrics.changes(plate, job, s)
            elif not job:
                record = result({}, missing=setup_errors)
            elif key == "01":
                record = geometry.placement(job, config, parts, s)
            elif key == "02":
                record = first_layer(args, s, job)
            elif key == "03":
                record = geometry.bridges(job, s)
            elif key == "08":
                record = geometry.artwork(job, sections, s)
            elif key == "09":
                record = geometry.thickness(job, s, sections)
            elif key == "10":
                record = geometry.finishes(job, s)
            elif key == "11":
                record = metrics.flow(job, s)
            elif key == "12":
                record = metrics.waste(job, s)
            missing = record["missing"] + invalid
            if key not in ("05", "06", "07"):
                missing.extend(setup_errors)
                if job:
                    missing.extend(annotation_issues(job, key, s))
                    for kind in ("geometry", "flow", "tool", "material"):
                        if (kind == "flow" and key != "11" or
                                kind in {"tool", "material"} and key not in {"01", "02", "04", "08", "11", "12"}):
                            continue
                        missing.extend(job.problems.get(kind, ()))
            if missing:
                if key == "12" and "saved_g_per_good" in record["data"]:
                    record["data"]["saved_g_per_good"] = None
                record = result(record["data"], record["findings"], missing)
            checks[key] = record
        except ERRORS as e:
            checks[key] = result({}, missing=[f"入力不足・未対応 {e}"])
    profiles = {k: job.settings.get(k) for k in ("printer_settings_id", "print_settings_id",
                "filament_settings_id", "layer_height", "initial_layer_print_height")} if job else None
    return dict(plate=args.plate, files=files, studio=job.version if job else None, profiles=profiles,
                warning=plate.get("warning_message") if plate else None,
                spec=spec, checks=checks)


def exit_code(report):
    rows = report["checks"].values()
    if any(row["status"] == "unknown" for row in rows):
        return 2
    return int(any(row["status"] == "review" for row in rows))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "gcode", "result", "spec", "baseline", "out"):
        parser.add_argument("--"+key, type=Path, required=key=="out")
    parser.add_argument("--plate", type=int, required=True)
    parser.add_argument("--checks", default="01,03,04", help='例 --checks "01,03,04"')
    args = parser.parse_args(argv)
    args.checks = args.checks.split(",")
    if len(args.checks) != len(set(args.checks)):
        parser.error("検査番号が重複")
    if set(args.checks)-set(CHECKS) or args.plate <= 0:
        parser.error('検査は01〜12を引用符付きで指定 (例 --checks "05,06,07")、プレートは1以上')
    try:
        args.out.mkdir(parents=True, exist_ok=False)
        report = audit(args)
        report["exit_code"] = exit_code(report)
        output = args.out / "audit.json"
        output.write_text(json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2),
                          encoding="utf8")
        for key, row in report["checks"].items():
            count = row["count"] if row["count"] is not None else "-"
            known = f"既知の指摘 {len(row['findings'])} 件" if row["missing"] and row["findings"] else ""
            print(key, row["status"], count, known, *row["missing"])
        if report["exit_code"] == 2:
            print("検査未完了。missing と既知の findings を確認", file=sys.stderr)
        print(output)
        return report["exit_code"]
    except ERRORS as e:
        print(f"検査未完了 {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
