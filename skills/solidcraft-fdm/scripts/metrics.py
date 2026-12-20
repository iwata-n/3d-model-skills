"""Plate estimates, effective selections, and user-supplied measurements."""
from collections import Counter
from contextlib import contextmanager
import math
import re

from shapely.errors import GEOSException

from paths import EPS, MODEL, TOWER, number
from slice_report import VERIFIED_STUDIO_VERSIONS, masses


@contextmanager
def capture(missing, name):
    """Isolate one independent observation without discarding earlier evidence."""
    try:
        yield
    except (ValueError, KeyError, TypeError, IndexError, AttributeError, OverflowError, GEOSException) as e:
        missing.append(f"{name} 未確認 {e}")


def items(values, missing, name):
    if not isinstance(values, list):
        missing.append(f"{name} は配列で指定")
        return []
    return values


def result(data, findings=(), missing=(), *, na=False, measured=False):
    findings = list(findings)
    missing = sorted(set(missing))
    status = ("unknown" if missing else "review" if findings else
              "not_applicable" if na else "measured" if measured else "checked")
    return dict(status=status, count=None if missing or na or measured else len(findings),
                findings=findings, missing=missing, data=data)


def pair(xs, low=-math.inf):
    if not isinstance(xs, (list, tuple)):
        raise ValueError("範囲は上下限の配列")
    a, b = (number(x, low) for x in xs)
    if a > b:
        raise ValueError("範囲逆転")
    return a, b


def positive_int(x):
    if type(x) is not int or x <= 0:
        raise ValueError(f"正整数が必要 {x}")
    return x


def yesno(value):
    if type(value) is not bool:
        raise ValueError("true/false が必要")
    return value


def fit(spec):
    h, H = pair(spec["hole_mm"], EPS)
    s, S = pair(spec["shaft_mm"], EPS)
    allowance = number(spec["hole_error_mm"], 0) + number(spec["shaft_error_mm"], 0)
    lo, hi = h-S-allowance, H-s+allowance
    data = dict(diametral_mm=[lo, hi], radial_mm=None)
    findings, missing = [], []
    with capture(missing, "真円・同軸"):
        if yesno(spec.get("round_coaxial", False)):
            data["radial_mm"] = [lo/2, hi/2]
    with capture(missing, "要求範囲"):
        a, b = pair(spec["required_mm"])
        if lo > b+EPS or hi < a-EPS:
            findings.append("要求範囲外")
        elif lo < a-EPS or hi > b+EPS:
            findings.append("要求境界をまたぐ。再測定")
    return result(data, findings, missing)


def load_test(spec):
    missing, findings = [], []
    if not isinstance(spec.get("direction"), str) or not spec["direction"].strip():
        missing.append("荷重方向不明")
    with capture(missing, "荷重"):
        if number(spec["load_N"], 0) < number(spec["required_N"], EPS):
            missing.append("要求荷重に未到達")
    with capture(missing, "反復数"):
        if positive_int(spec["cycles"]) < positive_int(spec["required_cycles"]):
            missing.append("要求反復数に未到達")
    with capture(missing, "亀裂"):
        if yesno(spec["cracked"]):
            findings.append("亀裂")
    with capture(missing, "永久変形"):
        if number(spec["set_mm"], 0) > number(spec["max_set_mm"], 0):
            findings.append("永久変形超過")
    return result(spec, findings, missing)


def adhesion(spec, parts):
    data, findings, missing = {}, [], []
    if parts:
        data["bed_faces_mm2"] = {k: part.surface.area for k, part in parts.items()}
    corners = ["左前", "右前", "右奥", "左奥"]
    required = items(spec.get("required_positions", corners), missing, "必要位置")
    positions = items(spec.get("positions", corners), missing, "測定位置")
    lifts = items(spec.get("lift_mm"), missing, "浮き実測")
    samples = {}
    values = []
    for i, value in enumerate(lifts):
        with capture(missing, f"測点{i+1}"):
            values.append(number(value, 0))
            pos = positions[i]
            if not isinstance(pos, str) or not pos.strip() or pos in samples:
                raise ValueError("位置不明・重複")
            samples[pos] = values[-1]
    if not required or len(positions) != len(lifts) or not values:
        missing.append("測定位置・点数不足または値と位置の数が不一致")
    for pos in required:
        if not isinstance(pos, str) or pos not in samples:
            missing.append(f"必要位置 {pos} 未測定")
    data.update(samples_mm=samples, required_positions=required,
                max_lift_mm=max(values, default=None))
    with capture(missing, "浮き許容値"):
        if values and max(values) > number(spec["max_lift_mm"], 0):
            findings.append("反り許容超過")
    return result(data, findings, missing)


def material_data(job, key, missing, cast=lambda v: number(v, EPS)):
    values = {}
    for i, v in enumerate(re.split("[,;]", job.settings.get(key, "")), 1):
        with capture(missing, f"材料{i} {key}"):
            values[i] = cast(v)
    return values


def selections(job):
    """Separate consecutive changes from replacement of a tool's resident material."""
    by_tool, transitions, tower_e = {}, [], Counter()
    last = current = None
    slots_known = True
    tools_known = not job.problems.get("tool")
    for m in job.moves():
        slots_known &= m.slot is not None
        tools_known &= m.nozzle is not None
        key = (m.slot, m.nozzle)
        if key != last:
            resident = by_tool.get(m.nozzle)
            current = dict(**m.where(), previous_material=last[0] if last else None,
                           previous_nozzle=last[1] if last else None, resident=resident,
                           same_nozzle_swap=(resident is not None and resident != m.slot),
                           first_model=None, tower_before_model=False)
            transitions.append(current)
            by_tool[m.nozzle] = m.slot
            last = key
        if m.feature == TOWER:
            tower_e[m.slot] += m.e
            if current["first_model"] is None:
                current["tower_before_model"] = True
        if m.feature in MODEL and current["first_model"] is None:
            current["first_model"] = m.where()
    tool_count = sum(a["nozzle"] != a["previous_nozzle"] for a in transitions[1:])
    materials = sum(a["material"] != a["previous_material"] for a in transitions[1:])
    swaps = sum(a["same_nozzle_swap"] for a in transitions)
    if not tools_known or not slots_known:
        for a in transitions:
            a["resident"] = a["same_nozzle_swap"] = None
    return dict(material_changes=materials if slots_known else None,
                tool_changes=tool_count if tools_known else None,
                same_nozzle_changes=swaps if tools_known and slots_known else None,
                runs=transitions), tower_e


def changes(plate, job, spec):
    findings, missing = [], []
    raw = plate.get("filament_change_times")
    filaments = items(plate.get("filaments"), missing, "材料一覧")
    data = dict(total_g=None, main_including_support_g=None, total_minus_main_g=None,
                studio_filament_change_times=raw, estimated_total_seconds=None,
                filaments=filaments, warning=plate.get("warning_message"),
                material_changes=None, tool_changes=None, same_nozzle_changes=None,
                runs=None, tower_command_g=None, measured_waste_g=None)
    with capture(missing, "造形時間"):
        data["estimated_total_seconds"] = number(plate["total_predication"], 0)
    with capture(missing, "合計質量"):
        data.update(masses(plate))
    if type(raw) is not int or raw < 0:
        missing.append("Studio交換欄不明")
    if data["main_including_support_g"] is None:
        missing.append("mainなし")
    used, unknown = set(), set()
    for idx, f in enumerate(filaments, 1):
        with capture(missing, f"材料一覧{idx}"):
            slot = positive_int(f["id"])
            unknown.add(slot)
            total = number(f["total_used_g"], 0)
            unknown.remove(slot)
            if total > 0:
                used.add(slot)
            if f.get("main_used_g") is not None and number(f["main_used_g"], 0) > total:
                findings.append(f"材料{slot}の総量−mainが負")
    needed = set()
    for i in items(spec.get("required_materials", []), missing, "必須材料"):
        with capture(missing, "必須材料"):
            needed.add(positive_int(i))
    if filaments:
        for i in sorted(needed - used - unknown):
            findings.append(f"指定した材料{i}の使用量なし")
    if not job:
        return result(data, findings, missing + ["経路なし。交換回数と塔は未検査"])
    counts, tower_e = selections(job)
    data.update(counts)
    model_slots = {m.slot for m in job.moves() if m.feature in MODEL}
    if None not in model_slots:
        for i in sorted(needed - model_slots):
            findings.append(f"材料{i}の部品押出なし")
    data.update(flush_tags=job.tagged_flush, virtual_flush_tags=job.tagged_virtual)
    if counts["same_nozzle_changes"] is None:
        missing.append("工具または材料の割当不明")
    elif job.version not in VERIFIED_STUDIO_VERSIONS:
        missing.append("Studio版に対する交換欄の定義未確認")
    elif raw is not None and counts["same_nozzle_changes"] != raw:
        findings.append("同一工具内材料交換とStudio交換欄に差。準備・未押出選択を照合")
    require_tower = False
    with capture(missing, "塔の要否"):
        require_tower = yesno(spec.get("require_tower", False))
    if require_tower:
        for event in counts["runs"][1:]:
            if not event["first_model"]:
                missing.append(f"行{event['row']}の部品開始点なし")
            elif not event["tower_before_model"]:
                findings.append(dict(reason="部品開始前の塔なし", **event["first_model"]))
    diameter = material_data(job, "filament_diameter", missing) if "filament_diameter" in job.settings else {}
    density = material_data(job, "filament_density", missing) if "filament_density" in job.settings else {}
    if (any(i not in diameter or i not in density for i in tower_e) or job.problems.get("geometry")
            or counts["same_nozzle_changes"] is None):
        missing.append("塔の材料径・密度・送り不明")
    else:
        data["tower_command_g"] = sum(
            e*math.pi*(diameter[i]/2)**2*density[i]/1000 for i, e in tower_e.items())
    return result(data, findings, missing)


def waste(job, spec):
    counts, _ = selections(job)
    if counts["same_nozzle_changes"] is None:
        return result({}, missing=["同一工具の交換数不明"])
    swaps = Counter((e["nozzle"], e["resident"], e["material"]) for e in counts["runs"]
                    if e["same_nozzle_swap"])
    if not swaps:
        return result(dict(pairs=[]), na=True)
    data = dict(pairs=[dict(nozzle=n, old=i, new=j, count=c) for (n, i, j), c in swaps.items()],
                saved_g_per_good=None, reference_difference_g_per_good=None)
    findings, missing = [], []
    with capture(missing, "材料情報"):
        ids, types = job.values("filament_ids"), job.values("filament_type")
        if any(ids[i-1] != ids[j-1] or types[i-1] != types[j-1] for _, i, j in swaps):
            findings.append("異材または異なる材料プロファイル。転用保留")
    with capture(missing, "比較条件"):
        if not (yesno(spec.get("same_material", False)) and yesno(spec.get("comparable", False))):
            missing.append("同材・同一成果物・試験条件を確認")
    for key in ("before", "after"):
        run = spec.get(key)
        if not isinstance(run, dict):
            missing.append(f"{key} 秤量結果なし")
            continue
        info = data[key] = {}
        with capture(missing, f"{key} 品質"):
            if not yesno(run["quality_ok"]):
                findings.append(f"{key} 品質不合格")
        with capture(missing, f"{key} 合格数"):
            info["good"] = positive_int(run["good"])
        if "good" not in info:
            continue
        parts = ("tower_g", "ejected_g", "support_g", "brim_g", "rejects_g", "other_g")
        recovered = {}
        for name in parts:
            with capture(missing, f"{key} {name}"):
                recovered[name] = number(run[name], 0)
        info["recovered_g"] = recovered
        if len(recovered) == len(parts):
            info["recovered_g_per_good"] = math.fsum(recovered.values()) / info["good"]
        for name, field, low in [("seconds", "seconds_per_good", EPS),
                                 ("total_error_g", "error_g_per_good", 0)]:
            with capture(missing, f"{key} {name}"):
                info[field] = number(run[name], low) / info["good"]
    if all("recovered_g_per_good" in data.get(k, {}) for k in ("before", "after")):
        delta = data["before"]["recovered_g_per_good"] - data["after"]["recovered_g_per_good"]
        data["reference_difference_g_per_good"] = delta
        if all("error_g_per_good" in data[k] for k in ("before", "after")):
            if abs(delta) <= sum(data[k]["error_g_per_good"] for k in ("before", "after")) + EPS:
                findings.append("差が測定誤差内")
        if delta < 0:
            findings.append("回収廃材増加")
        if not findings and not missing:
            data["saved_g_per_good"] = delta
    return result(data, findings, missing)


def flow(job, spec):
    peaks, short, missing, above = {}, [], [], []
    limits = material_data(job, "filament_max_volumetric_speed", missing)
    diam = material_data(job, "filament_diameter", missing)
    enabled = material_data(job, "slow_down_for_layer_cooling", missing, int)
    time_limits = material_data(job, "slow_down_layer_time", missing)
    seconds = spec.get("layer_seconds", {})
    for n, moves in job.layers.items():
        for i in {m.slot for m in moves if m.feature in MODEL}:
            if enabled.get(i) not in (0, 1):
                missing.append(f"材料{i} 冷却設定不明")
            elif enabled[i] and not seconds:
                missing.append("Studio層時間なし")
            elif enabled[i]:
                with capture(missing, f"第{n}層 材料{i} Studio層時間・減速閾値"):
                    duration = number(seconds[str(n)], EPS)
                    if duration < time_limits[i]:
                        short.append(dict(layer=n, material=i, seconds=duration, limit_s=time_limits[i]))
        for m in moves:
            i = m.slot
            if i not in diam or i not in limits or m.feed <= 0 or job.problems.get("flow"):
                reason = "材料径・上限・速度・倍率不明"
                if reason not in missing:
                    missing.append(reason)
                continue
            q = math.pi*(diam[i]/2)**2*m.e*m.feed/60/m.line.length
            if i not in peaks or q > peaks[i]["q_mm3_s"] or q > limits[i] + EPS:
                entry = dict(**m.where(), q_mm3_s=q, limit_mm3_s=limits[i],
                             length_mm=m.line.length, feed_mm_min=m.feed, e_mm=m.e)
                if i not in peaks or q > peaks[i]["q_mm3_s"]:
                    peaks[i] = entry
            if q > limits[i] + EPS:
                above.append(entry)
    return result(dict(peaks=peaks, short_layers=short), above + short, missing)
