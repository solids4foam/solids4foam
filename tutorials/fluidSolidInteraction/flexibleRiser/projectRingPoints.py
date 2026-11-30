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

Usage:
    projectRingPoints.py <points file> <nCirc> <ring radius>

where nCirc is the number of cells around the riser per quadrant in the
blockMeshDict, that is, before refinement.
"""

import math
import re
import sys


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)

    pointsFile = sys.argv[1]
    nCirc = int(sys.argv[2])
    ringRadius = float(sys.argv[3])

    # Angle between neighbouring points of a circular line after refinement
    dTheta = 2.0*math.pi/(8*nCirc)

    pointRe = re.compile(r"^\((\S+) (\S+) (\S+)\)$")

    with open(pointsFile) as f:
        lines = f.read().split("\n")

    nRing = 0
    nMoved = 0
    for i, line in enumerate(lines):
        match = pointRe.match(line)
        if not match:
            continue

        x, y, z = (float(c) for c in match.groups())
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
            lines[i] = "(%.12g %.12g %.12g)" % (x*scale, y*scale, z)
            nMoved += 1

    if nMoved == 0:
        sys.exit("Error: no points were moved in " + pointsFile)

    with open(pointsFile, "w") as f:
        f.write("\n".join(lines))

    print("Moved %d of the %d ring points in %s" % (nMoved, nRing, pointsFile))


if __name__ == "__main__":
    main()
