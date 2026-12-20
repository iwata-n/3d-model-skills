"""Read annotated, layer-ordered Bambu Studio G-code. Never execute G-code."""
from __future__ import annotations

from dataclasses import dataclass, field
import math
import re
import shapely as sh

from bambu import ARG, Retractions, arc, m1020_slot
from slice_report import VERIFIED_STUDIO_VERSIONS

WALL = {"Inner wall", "Outer wall", "Overhang wall"}
SOLID = WALL | {"Top surface", "Bottom surface", "Internal solid infill", "Gap infill"}
BRIDGE = {"Bridge", "Internal bridge", "Internal Bridge"}
MODEL = SOLID | BRIDGE | {"Sparse infill", "Floating vertical shell", "Ironing", "Unknown"}
SUPPORT = {"Support", "Support interface", "Support transition", "Support ironing"}
TOWER = "Prime tower"
AUX = SUPPORT | {TOWER, "Brim", "Skirt"}
LABEL = re.compile(r"; (?:OBJECT_ID|start printing object, unique label id):\s*(\d+)")
SELECT = re.compile(r"T(\d+)(?:\s|$)")
CHANGE = re.compile(r"; NOZZLE_CHANGE_(START|END)\s+OF(\d+)\s+NF(\d+)\s+ON(\d+)\s+NN(\d+)\b")
EPS = 1e-6


def number(x, low=-math.inf):
    if x is None:
        raise ValueError("欠測")
    if isinstance(x, bool) or not math.isfinite(float(x)) or float(x) < low:
        raise ValueError(f"範囲外の数値 {x}")
    return float(x)


@dataclass(slots=True)
class Move:
    layer: int
    z: float
    height: float
    label: int | None
    feature: str
    slot: int | None   # material ID, 1-based
    nozzle: int | None  # physical tool, 0-based
    line: sh.LineString
    width: float
    feed: float
    e: float
    row: int
    start: bool
    command_z: float | None = None
    interrupted: bool = False

    def where(self):
        return dict(layer=self.layer, z_mm=self.z, label=self.label, role=self.feature,
                    material=self.slot, nozzle=self.nozzle, row=self.row,
                    xy_mm=list(self.line.coords[0]), command_z_mm=self.command_z)


@dataclass
class Job:
    settings: dict = field(default_factory=dict)
    layers: dict = field(default_factory=dict)
    heights: dict = field(default_factory=dict)
    problems: dict = field(default_factory=dict)
    version: str | None = None
    weights: list = field(default_factory=list)
    tagged_flush: int = 0
    tagged_virtual: int = 0
    uncertain: dict = field(default_factory=dict)

    def issue(self, key, what):
        self.problems.setdefault(key, set()).add(what)

    def values(self, key, cast=str):
        values = self.settings.get(key, "")
        if not values:
            return []
        fields = re.split("[,;]", values)
        if any(not v.strip() for v in fields):
            raise ValueError(f"{key}に空欄")
        return [cast(v) for v in fields]

    def moves(self):
        for moves in self.layers.values():
            yield from moves


def tool_capacity(job):
    capacity = 1 if job.settings.get("printer_model") == "Bambu Lab A1 mini" else None
    for key in ("extruder_nozzle_count", "extruder_max_nozzle_count"):
        if key in job.settings:
            limit = int(job.settings[key])
            capacity = min(limit, capacity) if capacity is not None else limit
    return capacity


def validate_tools(job, assignments):
    capacity = tool_capacity(job)
    for slot, tool in assignments.items():
        if tool < 0 or (capacity is not None and tool >= capacity):
            job.issue("tool", f"材料{slot}の工具{tool}は機種・構成範囲外")
    if any(m.nozzle is None or m.slot is None for m in job.moves()):
        job.issue("tool", "押出材料・工具の選択不明")
    if job.problems.get("tool"):
        # No later annotation can repair a contradictory earlier assignment.
        for m in job.moves():
            m.nozzle = None


def parse(lines):
    job = Job()
    n = 0
    layer_count = z = h = label = slot = None
    width = feed = e = z_offset = 0.
    x = y = command_z = None
    retractions = Retractions()
    relative = relative_e = None
    changing = flushing = wiping = False
    feature = ""
    explicit_width = False
    interrupted = True
    previous = None
    nozzles = {}
    material_count = 255
    pending = expected = None
    tool_change = None
    ended = False

    def assign(material, tool):
        if nozzles.setdefault(material, tool) != tool:
            job.issue("tool", f"{row}行 材料{material}の出力マップ・注釈・工具選択が不一致")

    for row, raw in enumerate(lines, 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(";"):
            if line == "; MACHINE_END_GCODE_START":
                ended = True
                break
            if line in ("; CHANGE_LAYER", ";LAYER_CHANGE"):
                n += 1
                job.layers[n] = []
                label = z = h = None
                explicit_width, feature = False, ""
                interrupted = True
            elif line.startswith("; Z_HEIGHT:"):
                z = number(line.split(":")[1], EPS)
                if n in job.heights and abs(z - job.heights[n][0]) > EPS:
                    job.issue("geometry", f"第{n}層内のZ_HEIGHT不一致")
            elif line.startswith("; LAYER_HEIGHT:"):
                h = number(line.split(":")[1], EPS)
                if n and z is not None:
                    job.heights.setdefault(n, (z, h))
            elif line.startswith("; LINE_WIDTH:"):
                width = number(line.split(":")[1], EPS)
                explicit_width = True
            elif line.startswith("; FEATURE:"):
                feature = line.split(":", 1)[1].strip()
            elif match := LABEL.match(line):
                label = int(match[1])
            elif line.startswith("; stop printing object"):
                label = None
            elif line == "; FilamentChangeGCodeStart":
                changing = True
            elif line == "; FilamentChangeGCodeEnd":
                changing = False
            elif line in ("; FLUSH_START", "; VFLUSH_START"):
                flushing = True
                if n and line == "; FLUSH_START":
                    job.tagged_flush += 1
                elif n:
                    job.tagged_virtual += 1
            elif line in ("; FLUSH_END", "; VFLUSH_END"):
                flushing = False
            elif line in ("; WIPE_START", "; WIPE_END"):
                wiping = line.endswith("START")
            elif match := CHANGE.match(line):
                old_id, new_id, old_tool, new_tool = assignment = tuple(map(int, match.groups()[1:]))
                assign(old_id + 1, old_tool)
                assign(new_id + 1, new_tool)
                if match[1] == "START":
                    if tool_change is not None:
                        job.issue("tool", "工具交換開始が重複")
                    if slot != old_id + 1 or expected is not None:
                        job.issue("tool", f"{row}行 交換前の材料が選択と不一致")
                    expected = new_id + 1
                    tool_change = assignment
                else:
                    if tool_change != assignment:
                        job.issue("tool", "工具交換開始と終了が不一致")
                    tool_change = None
            elif line.startswith("; NOZZLE_CHANGE"):
                job.issue("tool", "未対応のノズル注釈")
            elif not n:
                if line.startswith("; BambuStudio "):
                    job.version = line.split()[2]
                elif line.startswith("; total layer number:"):
                    layer_count = int(line.split(":")[1])
                elif line.startswith("; total filament weight [g]"):
                    job.weights = [number(x, 0) for x in line.split(":")[1].split(",")]
                elif " = " in line:
                    key, val = line[1:].strip().split(" = ", 1)
                    job.settings[key] = val
                    if key in {"filament_ids", "filament_colour", "filament_nozzle_map"}:
                        material_count = min(material_count, len(job.values(key)))
                    if key == "filament_nozzle_map":
                        for material, tool in enumerate(job.values(key, int), 1):
                            assign(material, tool)
            continue

        code = line.partition(";")[0].strip()
        cmd = code.split()[0]
        if cmd in ("G20", "G18", "G19", "M200"):
            raise ValueError(f"{row}行 未対応の単位・円弧面・体積押出 {cmd}")
        if cmd in ("M82", "M83"):
            relative_e = cmd == "M83"
        elif cmd in ("G90", "G91"):
            relative = cmd == "G91"
        elif cmd in ("M220", "M221"):
            if "S" in code and not re.search(r"\bS100(?:\.0*)?(?:\s|$)", code):
                job.issue("flow", "速度または流量倍率の上書き")
        elif m620 := re.match(r"M620\s+S(\d+)A\b", code):
            pending = int(m620[1]) + 1 if int(m620[1]) < 255 else None
        elif (sel := SELECT.match(code)) or cmd == "M1020":
            if sel:
                idx = int(sel[1])
                if idx >= 255:
                    continue
                selected = idx + 1
            else:
                try:
                    selected = m1020_slot(code, row, material_count)
                except ValueError as error:
                    job.issue("tool", str(error))
                    # The unknown tool's retraction balance also affects XY coverage.
                    job.issue("geometry", str(error))
                    slot = None
                    interrupted = True
                    continue
            interrupted |= slot != selected
            slot = selected
            if any(v is not None and v != slot for v in (pending, expected)):
                job.issue("tool", f"{row}行 M620・交換注釈と選択材料不一致")
            pending = expected = None
            a = dict(ARG.findall(code))
            if "H" in a:
                assign(slot, int(a["H"]))
        elif cmd == "G4":
            interrupted = True
        elif cmd in ("G0", "G1", "G2", "G3", "G92"):
            a = {k: float(v) for k, v in ARG.findall(code)}
            if cmd == "G92":
                x, y, e = a.get("X", x), a.get("Y", y), a.get("E", e)
                if "Z" in a:
                    if command_z is None:
                        command_z = a["Z"]
                    z_offset = command_z - a["Z"]
                continue
            old = x, y
            old_z = command_z
            if "Z" in a:
                if relative:
                    if command_z is not None:
                        command_z += a["Z"]
                else:
                    command_z = a["Z"] + z_offset
            if relative:
                x = None if x is None else x + a.get("X", 0)
                y = None if y is None else y + a.get("Y", 0)
            else:
                x, y = a.get("X", x), a.get("Y", y)
            feed = a.get("F", feed)
            delta = a.get("E", 0) if relative_e else a.get("E", e) - e
            e += delta
            if not n or changing or flushing:
                continue
            curved = cmd in ("G2", "G3")
            net = retractions.advance(nozzles.get(slot, ("slot", slot)), delta,
                                      old == (x, y) and not curved)
            if not net or wiping or (old == (x, y) and not curved):
                if old != (x, y) or delta < 0 or old_z != command_z or curved:
                    interrupted = True
                continue
            if feature == "Custom" and label is None:
                continue
            if relative is None or relative_e is None:
                raise ValueError(f"{row}行 XYまたはEモード不明")
            if pending is not None or expected is not None:
                job.issue("tool", "M620または交換注釈後の材料選択未確認")
                slot = None
            # Studio sometimes suppresses repeated annotations across a layer
            # boundary. Keep the path, but never infer solid fill from a prior layer.
            if not feature and label is not None:
                job.uncertain.setdefault(n, set()).add("FEATURE")
                feature = "Unknown"
            if not explicit_width:
                job.uncertain.setdefault(n, set()).add("LINE_WIDTH")
            if feature not in MODEL | AUX:
                raise ValueError(f"{row}行 未対応または欠落した線種 {feature!r}")
            if feature in MODEL and label is None:
                raise ValueError(f"{row}行 部品ラベルなし")
            if None in (*old, x, y, z, h) or not 0 < width < 10:
                raise ValueError(f"{row}行 XY・Z_HEIGHT・LAYER_HEIGHT・LINE_WIDTH不明")
            if (command_z is None or abs(command_z-z) > 1e-4 or
                    old_z is not None and abs(old_z-z) > 1e-4):
                job.issue("geometry", f"第{n}層 押出指令ZとZ_HEIGHT不一致または不明")
            if command_z is not None and (command_z < 0 or
                    command_z > float(job.settings.get("printable_height", "inf")) + EPS):
                job.issue("geometry", f"第{n}層 押出指令Zが造形範囲外")
            if curved and a.get("P", 1) != 1:
                raise ValueError(f"{row}行 複数周の押出円弧")
            points = arc(old, (x, y), a, cmd == "G2") if curved else [old, (x, y)]
            path = sh.LineString(points)
            if not path.length or not path.is_valid:
                raise ValueError(f"{row}行 押出経路不正")
            if net < delta - 1e-5:
                job.issue("geometry", "復帰とXY押出が同一命令")
            tool = nozzles.get(slot)
            identity = label, feature, slot
            start = interrupted or previous != identity
            job.layers[n].append(Move(n, z, h, label if feature in MODEL else None,
                                      feature, slot, tool, path, width, feed, net, row, start,
                                      command_z, interrupted))
            interrupted, previous = False, identity
        elif n and not changing and (cmd.startswith("G") and cmd not in
                                    {"G4", "G17", "G21", "G392", "G39", "G39.3"} or cmd in {"M200", "M600"}):
            raise ValueError(f"{row}行 未対応の移動・単位・手動交換 {cmd}")
    if changing or flushing or wiping:
        raise ValueError("交換・清掃注釈の終端なし")
    if tool_change is not None or expected is not None:
        job.issue("tool", "工具交換終了または選択なし")
    if not n or layer_count != n or not ended or not all(job.layers.values()):
        raise ValueError("層数不一致・空層または終端欠落")
    if job.settings.get("print_sequence") != "by layer":
        raise ValueError("層順造形の確認不可")
    if job.settings.get("enable_filament_dynamic_map") == "1":
        job.issue("tool", "動的ノズル割当は対象外")
    validate_tools(job, nozzles)
    if job.version not in VERIFIED_STUDIO_VERSIONS:
        job.issue("geometry", "未検証のStudio版または版情報なし")
    if len(set(job.values("nozzle_diameter", float))) > 1:
        job.issue("geometry", "混径の独立積層は対象外")
    if any(n not in job.heights or (n > 1 and job.heights[n][0] <= job.heights[n-1][0])
           for n in job.layers):
        job.issue("geometry", "Zまたは積層順が不明")
    elif any(abs(z - h - (job.heights[i-1][0] if i > 1 else 0)) > 1e-4
             for i, (z, h) in job.heights.items()):
        job.issue("geometry", "公称層境界のZ不連続")
    return job
