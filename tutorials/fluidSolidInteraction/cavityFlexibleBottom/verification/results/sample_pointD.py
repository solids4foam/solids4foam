#!/usr/bin/env python3
"""Print the solid point displacement, pointD, at mesh nodes of a case.

For each requested (x, y), the nodes at that position, one per spanwise
plane, are found in constant/solid/polyMesh/points, and their pointD values
at the given time are printed with their mean. The point and field files
must be written in ASCII.

Usage:
    sample_pointD.py CASE [--time TIME] [--x X] [--y Y [Y ...]]

The default time is the latest time with a solid pointD field, and the
default nodes are x = 4 and y = 0, -0.2 and -0.4: the top (wetted) surface,
the mid-thickness and the underside of the plate of the tutorial.
"""

import argparse
import os
import re
import sys

import numpy as np

NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
VECTOR = re.compile(
    r"\(\s*(" + NUMBER + r")\s+(" + NUMBER + r")\s+(" + NUMBER + r")\s*\)"
)


def read_vector_list(path, start_pattern):
    """Return the vector list that follows start_pattern in an ASCII file.

    The last group of start_pattern is the list size, and the pattern ends
    at the opening parenthesis of the list.
    """
    with open(path) as f:
        text = f.read()

    if re.search(r"\bformat\s+binary\s*;", text):
        sys.exit(f"{path} is binary: write the case in ASCII")

    match = re.search(start_pattern, text)
    if match is None:
        sys.exit(f"No vector list found in {path}")

    size = int(match.group(match.lastindex))
    values = []
    for vector in VECTOR.finditer(text, match.end()):
        values.append([float(c) for c in vector.groups()])
        if len(values) == size:
            break

    if len(values) != size:
        sys.exit(f"{path}: read {len(values)} of {size} vectors")

    return np.array(values)


def latest_time(case):
    """Return the name of the latest time directory with a solid pointD."""
    times = []
    for name in os.listdir(case):
        try:
            value = float(name)
        except ValueError:
            continue
        if os.path.isfile(os.path.join(case, name, "solid", "pointD")):
            times.append((value, name))

    if not times:
        sys.exit(f"No time directory with solid/pointD in {case}")

    return max(times)[1]


def main():
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n", 1)[0]
    )
    parser.add_argument("case", help="case directory")
    parser.add_argument("--time", help="time directory (default: latest)")
    parser.add_argument("--x", type=float, default=4.0)
    parser.add_argument(
        "--y", type=float, nargs="+", default=[0.0, -0.2, -0.4]
    )
    parser.add_argument(
        "--tol", type=float, default=1e-9, help="node position tolerance"
    )
    args = parser.parse_args()

    time = args.time or latest_time(args.case)

    points = read_vector_list(
        os.path.join(args.case, "constant", "solid", "polyMesh", "points"),
        r"\n(\d+)\s*\(",
    )
    pointD = read_vector_list(
        os.path.join(args.case, time, "solid", "pointD"),
        r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(",
    )

    if len(points) != len(pointD):
        sys.exit(
            f"{len(points)} points but {len(pointD)} pointD values: the "
            "mesh and the field do not match"
        )

    print(f"# time {time}, x = {args.x}")
    print("# y  mean(Dx)  mean(Dy)  Dy at each node")
    for y in args.y:
        nodes = np.where(
            (np.abs(points[:, 0] - args.x) < args.tol)
            & (np.abs(points[:, 1] - y) < args.tol)
        )[0]

        if len(nodes) == 0:
            sys.exit(f"No mesh node at x = {args.x}, y = {y}")

        mean = pointD[nodes].mean(axis=0)
        print(y, mean[0], mean[1], pointD[nodes, 1].tolist())


if __name__ == "__main__":
    main()
