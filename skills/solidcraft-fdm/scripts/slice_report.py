"""Summarize Bambu Studio CLI estimates from a native slice result.json."""

import argparse
import json
import math
from pathlib import Path


# Exact G-code header versions verified for both path annotations and the
# meaning of filament_change_times. See ../references/audit.md before adding one.
VERIFIED_STUDIO_VERSIONS = frozenset({"02.09.02.65"})


def masses(plate):
    """Studio estimates. Main includes support. The difference isn't weighed waste."""
    items = plate["filaments"]
    ids = [f["id"] for f in items]
    if not ids or len(set(ids)) != len(ids) or any(type(i) is not int or i < 1 for i in ids):
        raise ValueError("材料IDなし・不正・重複")
    for f in items:
        for key in ("total_used_g", "main_used_g"):
            if key == "main_used_g" and f.get(key) is None:
                continue
            if type(f[key]) not in (int, float) or not math.isfinite(f[key]) or f[key] < 0:
                raise ValueError(f"材料質量が不正 {key}")
    total = math.fsum(f["total_used_g"] for f in items)
    main = (math.fsum(f["main_used_g"] for f in items)
            if all(f.get("main_used_g") is not None for f in items) else None)
    return dict(total_g=total, main_including_support_g=main,
                total_minus_main_g=round(total - main, 10) if main is not None else None)


def indexed_plates(result):
    if not isinstance(result, dict):
        raise ValueError("Bambu Studio の result.json を指定してください")
    detail = result.get("error_string")
    if result.get("return_code") != 0 or detail not in (None, "", "Success", "Success."):
        detail = detail or result.get("return_code")
        raise ValueError(f"Bambu Studio の処理に失敗しました ({detail})")

    plates = result.get("sliced_plates")
    if not isinstance(plates, list) or not plates:
        raise ValueError("スライス済みのプレートがありません。--slice の出力を指定してください")

    indexed = {}
    for plate in plates:
        plate_id = plate["id"]
        if type(plate_id) is not int or plate_id < 1:
            raise ValueError("プレートIDは正整数")
        if plate_id in indexed:
            raise ValueError(f"プレートIDが重複しています: {plate_id}")
        indexed[plate_id] = plate
    index = result.get("plate_index")
    if type(index) is not int or index < 0 or (index and set(indexed) != {index}):
        raise ValueError("plate_index とスライス済みプレートIDの不一致")
    return indexed


def summarize(result, expected_plates=None):
    plates = indexed_plates(result)
    if expected_plates and set(plates) != set(expected_plates):
        raise ValueError(f"期待したプレート {sorted(expected_plates)} と結果 {sorted(plates)} が異なります")
    rows = []
    for plate_id, plate in plates.items():
        seconds = plate["total_predication"]
        if type(seconds) not in (int, float) or not math.isfinite(seconds) or seconds < 0:
            raise ValueError("造形時間が不正")
        rows.append({
            "plate": plate_id,
            "objects": [obj["name"] for obj in plate["objects"]],
            "estimated_total_seconds": round(plate["total_predication"]),
            "filament_changes": plate.get("filament_change_times"),  # legacy raw field
            "filament_changes_source": (
                f"filament_change_times ({', '.join(sorted(VERIFIED_STUDIO_VERSIONS))}: "
                "same-nozzle material changes)"),
            **masses(plate),
            "filaments": [
                {"slot": filament["id"], "grams": round(filament["total_used_g"], 2)}
                for filament in plate["filaments"]
            ],
            "warning_message": plate.get("warning_message"),
        })

    return {
        "plates": rows,
        "estimated_total_seconds": sum(row["estimated_total_seconds"] for row in rows),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", type=Path, help="Bambu Studio CLI の result.json")
    parser.add_argument("--expect-plates", nargs="+", type=int, metavar="ID", help="出力に含まれるプレートID一式")
    args = parser.parse_args()
    try:
        result = json.loads(args.result.read_text(encoding="utf-8"))
        report = summarize(result, args.expect_plates)
    except (OSError, ValueError, KeyError, TypeError, AttributeError, OverflowError) as error:
        parser.exit(1, f"スライス集計未完了: {error}\n")

    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
