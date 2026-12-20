"""Make two synthetic closed test bars in mm. No source models required."""
import argparse
from pathlib import Path
import struct


def bar(path, thickness):
    vertices = [(x, y, z) for z in (0, 2) for x, y in
                [(0, 0), (thickness, 0), (thickness, 4), (0, 4)]]
    triangles = [(2, 1, 0), (3, 2, 0), (4, 5, 6), (4, 6, 7)]
    for i in range(4):
        j = (i + 1) % 4
        triangles.extend([(i, j, j+4), (i, j+4, i+4)])
    with path.open("xb") as output:
        output.write(struct.pack("<80sI", b"synthetic bar", len(triangles)))
        for a, b, c in triangles:
            output.write(struct.pack("<12fH", 0, 0, 0, *vertices[a], *vertices[b], *vertices[c], 0))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="新規出力先")
    args = parser.parse_args()
    try:
        args.folder.mkdir(parents=True, exist_ok=False)
        bar(args.folder / "thin.stl", 0.25)
        bar(args.folder / "thick.stl", 1.0)
    except OSError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
