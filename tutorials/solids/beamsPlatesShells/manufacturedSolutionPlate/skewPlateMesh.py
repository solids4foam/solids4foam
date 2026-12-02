#!/usr/bin/env python3
"""Skew the one-layer plate mesh smoothly in its plane.

Every point is moved by the fixed smooth mapping

    x -> x + a L sin(pi x / L) sin(2 pi y / W)
    y -> y + a W sin(2 pi x / L) sin(pi y / W)

which vanishes on the plate edges, so the edges stay straight and their
points in place, while the cells, including those along the edges, become
non-orthogonal. The mapping does not depend on the mesh, so the skewness is
the same on every refinement level and the meshes form a consistent family
for a convergence study. The amplitude a is given on the command line
(default 0.05, a non-orthogonality of about 18 degrees). Run from the case
directory after blockMesh; the points in constant/polyMesh are overwritten.
"""

import math
import re
import sys
from pathlib import Path

POINTS = Path("constant") / "polyMesh" / "points"

# Plate side lengths, as in system/blockMeshDict
L = 10.0
W = 10.0


def main() -> None:
    amplitude = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
    if not POINTS.is_file():
        raise SystemExit("run blockMesh before skewPlateMesh.py")

    text = POINTS.read_text()
    header_end = text.index("}") + 1
    open_paren = text.index("(", header_end)
    close_paren = text.rindex(")")
    points = []
    for m in re.findall(r"\(([^()]*)\)", text[open_paren + 1:close_paren]):
        x, y, z = (float(v) for v in m.split())
        points.append(
            (
                x + amplitude * L * math.sin(math.pi * x / L)
                * math.sin(2.0 * math.pi * y / W),
                y + amplitude * W * math.sin(2.0 * math.pi * x / L)
                * math.sin(math.pi * y / W),
                z,
            )
        )

    POINTS.write_text(
        text[:open_paren + 1]
        + "\n"
        + "\n".join("(%.12g %.12g %.12g)" % p for p in points)
        + "\n"
        + text[close_paren:]
    )
    print(f"Skewed {len(points)} points with amplitude {amplitude:g}")


if __name__ == "__main__":
    main()
