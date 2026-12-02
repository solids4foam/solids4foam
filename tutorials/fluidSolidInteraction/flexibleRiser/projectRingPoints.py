#!/usr/bin/env python3
"""Move the points that refineMesh added to the O-grid ring onto circles.

refineMesh puts new points at the middle of the straight mesh edges, so the
points that it adds between two neighbouring points of a circular mesh line
lie on the chord rather than on the circle. As a result, the riser surface of
the fluid mesh does not coincide with that of the solid mesh, whose points
are all on the circle of radius D/2.

This script moves these points radially back onto their circle, so that the
fluid and solid meshes conform at the interface. It must be run exactly once,
after refineMesh has refined the cells next to the riser once.

The points file can be in ascii or in binary format.

Usage:
    projectRingPoints.py <points file> <nCirc> <ring radius>

where nCirc is the number of cells around the riser per quadrant in the
blockMeshDict, that is, before refinement.
"""

import math
import re
import struct
import sys


def readPoints(pointsFile):
    """Return the text before the points, the points and the text after them.

    The points file can be in ascii or in binary format.
    """
    with open(pointsFile, "rb") as f:
        data = f.read()

    # The number of points and the opening bracket follow the FoamFile header
    headerEnd = data.index(b"}")
    match = re.compile(rb"\n(\d+)\s*\(").search(data, headerEnd)
    if not match:
        sys.exit("Error: cannot find the list of points in " + pointsFile)
    nPoints = int(match.group(1))
    start = match.end()

    header = data[:headerEnd]
    binary = re.search(rb"format\s+binary;", header) is not None

    if binary:
        if b"LSB" not in header or b"scalar=64" not in header:
            sys.exit(
                "Error: the binary points in " + pointsFile + " are not "
                "little-endian double precision numbers"
            )
        end = start + 24*nPoints
        coords = struct.unpack("<%dd" % (3*nPoints), data[start:end])
    else:
        end = data.index(b"\n)", start) + 1
        coords = [
            float(c)
            for c in data[start:end].replace(b"(", b" ").replace(b")", b" ")
            .split()
        ]
        if len(coords) != 3*nPoints:
            sys.exit("Error: cannot read the points in " + pointsFile)

    points = [list(coords[i:i + 3]) for i in range(0, 3*nPoints, 3)]

    return data[:start], points, data[end:], binary


def writePoints(pointsFile, before, points, after, binary):
    """Write the points in the format in which they were read."""
    if binary:
        body = struct.pack(
            "<%dd" % (3*len(points)), *(c for point in points for c in point)
        )
    else:
        body = "".join(
            "\n(%.12g %.12g %.12g)" % tuple(point) for point in points
        ).encode() + b"\n"

    with open(pointsFile, "wb") as f:
        f.write(before + body + after)


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)

    pointsFile = sys.argv[1]
    nCirc = int(sys.argv[2])
    ringRadius = float(sys.argv[3])

    # Angle between neighbouring points of a circular line after refinement
    dTheta = 2.0*math.pi/(8*nCirc)

    before, points, after, binary = readPoints(pointsFile)

    nRing = 0
    nMoved = 0
    for point in points:
        x, y, z = point
        r = math.hypot(x, y)
        if r > ringRadius*(1.0 + 1e-6):
            continue
        nRing += 1

        # The points of the block mesh are at 45 degrees plus a multiple of
        # 2*dTheta; the points added by refineMesh are halfway between them
        k = math.atan2(y, x)/dTheta
        kRound = round(k)
        if abs(k - kRound) > 1e-3:
            sys.exit(
                "Error: the point (%g %g %g) is not on a radial line of the "
                "refined ring: check nCirc and the ring radius" % (x, y, z)
            )

        if (kRound - nCirc) % 2 != 0:
            scale = 1.0/math.cos(dTheta)
            point[0] = x*scale
            point[1] = y*scale
            nMoved += 1

    if nMoved == 0:
        sys.exit("Error: no points were moved in " + pointsFile)

    writePoints(pointsFile, before, points, after, binary)

    print("Moved %d of the %d ring points in %s" % (nMoved, nRing, pointsFile))


if __name__ == "__main__":
    main()
