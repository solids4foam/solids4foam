#!/usr/bin/env python3
"""Verification of the high-order newtonIcoFluid residual on curved walls.

The studies solve the steady Navier-Stokes equations for the flow between two
concentric cylinders, the Taylor-Couette flow, on meshes of the tutorial
annulus. The mesh walls are polygons with their vertices on the cylinders.
The computed cell values are compared with the exact cell averages, which are
integrated over each cell with Gauss quadrature. The pressure is compared up
to a constant.

- exactness: both cylinders rotate at the inner cylinder's rate, so the fluid
  rotates as a rigid body, with u = omega (-y, x) and p = omega^2 r^2/2. The
  velocity is linear and the pressure quadratic, so a k-exact residual with
  k >= 2 reproduces them to round-off on any mesh. The check passes when the
  errors are below EXACTNESS_TOLERANCE on every mesh.
- order: the inner cylinder rotates and the outer one is at rest, and the
  walls carry the exact velocity (boundaryData exact). The flat wall faces
  then carry no geometric error.
- wall: the same flow, with the velocity of the rotating walls on the flat
  faces (boundaryData wall), as a wall condition would give.
- curvedWall: the same flow, with the velocity of the rotating walls given at
  the points of the cylinders that match the face quadrature points
  (boundaryData curvedWall). The k-exact residual imposes it there in its
  wall-face reconstruction.

In the order, wall and curvedWall studies the observed order of the L2 error
between the two finest meshes must be at least the expected order (see
EXPECTED) minus ORDER_TOLERANCE. The studies run the second-order residual
(secondOrder) and the k-exact residual with polynomialOrder 2 or 3 (k2, k3).
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve()
VERIFICATION = SCRIPT.parents[1]
TUTORIAL = VERIFICATION.parent
WORK = VERIFICATION / "work"
OUTPUT_ROOT = VERIFICATION / "postProcessing"

# The end time of the one steady step
END_TIME = 1.0

EXACTNESS_TOLERANCE = 1e-9
ORDER_TOLERANCE = 0.2

# Configurations: name -> polynomial order (0 for the second-order residual)
CONFIGS = {"secondOrder": 0, "k2": 2, "k3": 3}

# Minimum orders of the order and wall studies: (velocity, pressure). With
# the exact wall data k = 3 is fourth order. Its pressure is in general one
# order lower (issue #868), but on these smooth meshes it is fourth order
# away from the inner cylinder, where the exact pressure has a non-zero
# normal gradient. In the cells next to it the order of the maximum pressure
# error rises from 2.7 to 3.7 on levels 2 to 6. One cell layer with an error
# of order q adds an error of order q + 1/2 to the L2 norm, whose order is
# 4.07 between levels 4 and 5 and 4.14 between levels 5 and 6. Should the
# near-wall order fall to three on finer meshes, the L2 order would tend to
# 3.5 and the pressure expectation would need to follow.
# With the rotating wall data on the flat faces the O(h^2) distance between
# the faces and the cylinders limits k = 3 to second order. Given on the
# cylinders, the same data keep k = 3 fourth order
EXPECTED = {
    "order": {"secondOrder": (2, 2), "k2": (2, 2), "k3": (4, 4)},
    "wall": {"secondOrder": (2, 2), "k2": (2, 2), "k3": (2, 2)},
    "curvedWall": {"secondOrder": (2, 2), "k2": (2, 2), "k3": (4, 4)},
}

DEFAULT_CONFIGS = {
    "exactness": ["k3"],
    "order": ["secondOrder", "k3"],
    "wall": ["k3"],
    "curvedWall": ["k3"],
}

# Level L has nr = 2^L cells across the gap and nt = 5*2^(L - 1) cells in
# each quarter of the annulus, so 10*4^L cells
DEFAULT_LEVELS = {
    "exactness": [1, 2, 3],
    "order": [2, 3, 4, 5],
    "wall": [2, 3, 4, 5],
    "curvedWall": [2, 3, 4, 5],
}

# Gauss-Legendre points and weights on [-1, 1], exact for degree 9
GAUSS = [
    (-0.9061798459386640, 0.2369268850561891),
    (-0.5384693101056831, 0.4786286704993665),
    (0.0, 0.5688888888888889),
    (0.5384693101056831, 0.4786286704993665),
    (0.9061798459386640, 0.2369268850561891),
]


def openfoam_env() -> dict:
    """The environment of the OpenFOAM commands.

    macOS drops DYLD_LIBRARY_PATH when a protected interpreter such as
    /usr/bin/env starts this script; restore it as OpenFOAM does.
    """
    env = dict(os.environ)
    if sys.platform == "darwin" and not env.get("DYLD_LIBRARY_PATH") \
            and env.get("FOAM_LD_LIBRARY_PATH"):
        env["DYLD_LIBRARY_PATH"] = env["FOAM_LD_LIBRARY_PATH"]
    return env


def run(command: list[str], cwd: Path, log: Path) -> None:
    with log.open("w") as output:
        result = subprocess.run(
            command, cwd=cwd, stdout=output, stderr=subprocess.STDOUT,
            env=openfoam_env(),
        )
    if result.returncode != 0:
        raise RuntimeError(
            f"'{' '.join(command)}' failed in {cwd}; see {log}"
        )


def substitute(path: Path, pattern: str, value: str, count: int) -> None:
    """Replace the expected number of matches of pattern with value."""
    text, found = re.subn(pattern, value, path.read_text(), flags=re.M)
    if found != count:
        raise RuntimeError(
            f"Expected {count} matches of '{pattern}' in {path}, got {found}"
        )
    path.write_text(text)


def read_properties(case: Path) -> dict:
    """The radii and angular velocities of constant/taylorCouetteProperties."""
    path = case / "constant" / "taylorCouetteProperties"
    text = path.read_text()
    properties = {}
    for name in ("innerRadius", "outerRadius", "innerOmega", "outerOmega"):
        match = re.search(rf"^\s*{name}\s+(\S+)\s*;", text, re.M)
        if match is None:
            raise RuntimeError(f"No {name} entry in {path}")
        properties[name] = float(match.group(1))
    return properties


def coefficients(properties: dict) -> tuple[float, float]:
    """A and B of the exact velocity u_theta = A r + B/r."""
    r1_sqr = properties["innerRadius"]**2
    r2_sqr = properties["outerRadius"]**2
    omega1 = properties["innerOmega"]
    omega2 = properties["outerOmega"]
    a = (omega2*r2_sqr - omega1*r1_sqr)/(r2_sqr - r1_sqr)
    b = (omega1 - omega2)*r1_sqr*r2_sqr/(r2_sqr - r1_sqr)
    return a, b


def exact_solution(x: float, y: float, a: float, b: float) -> tuple:
    """Exact (u, v, p), with p = a^2 r^2/2 + 2 a b ln(r) - b^2/(2 r^2)."""
    r_sqr = x*x + y*y
    u_theta_over_r = a + b/r_sqr
    p = 0.5*a*a*r_sqr + a*b*math.log(r_sqr) - 0.5*b*b/r_sqr
    return -y*u_theta_over_r, x*u_theta_over_r, p


def prepare_case(case: Path, study: str, config: str, level: int) -> None:
    if case.exists():
        shutil.rmtree(case)
    case.mkdir(parents=True)
    for name in ("constant", "system", "0.orig"):
        shutil.copytree(TUTORIAL / name, case / name)
    shutil.copytree(case / "0.orig", case / "0")

    block_mesh = case / "system" / "blockMeshDict"
    substitute(block_mesh, r"^nr\s+\d+;", f"nr      {2**level};", 1)
    substitute(block_mesh, r"^nt\s+\d+;", f"nt      {5*2**level//2};", 1)

    fluid_properties = case / "constant" / "fluidProperties"
    k = CONFIGS[config]
    if k == 0:
        substitute(fluid_properties, r"highOrderResidual\s+yes;",
                   "highOrderResidual no;", 1)
        # Gauss linear is there for the high-order residual. The
        # second-order residual uses linearUpwind, as the
        # decayingTaylorGreenVortex tutorial does
        substitute(case / "system" / "fvSchemes",
                   r"div\(phi,U\)(\s+)Gauss linear;",
                   r"div(phi,U)\g<1>Gauss linearUpwind grad(U);", 1)
    else:
        substitute(fluid_properties, r"polynomialOrder(\s+)3;",
                   rf"polynomialOrder\g<1>{k};", 2)

    if study == "exactness":
        # Rotate the outer cylinder with the inner one
        properties = read_properties(case)
        omega = properties["innerOmega"]
        substitute(case / "constant" / "taylorCouetteProperties",
                   r"^(outerOmega\s+)\S+;", rf"\g<1>{omega!r};", 1)
        # The normal gradient of p = omega^2 r^2/2 on the walls, for the
        # second-order residual
        gradients = {
            "inner": -omega**2*properties["innerRadius"],
            "outer": omega**2*properties["outerRadius"],
        }
        for patch, gradient in gradients.items():
            substitute(
                case / "0" / "p",
                rf"(^\s*{patch}\s*\{{[^}}]*?gradient\s+uniform\s+)[^;]+;",
                rf"\g<1>{gradient!r};", 1,
            )
    elif study in ("wall", "curvedWall"):
        substitute(case / "0" / "U", r"boundaryData(\s+)exact;",
                   rf"boundaryData\g<1>{study};", 1)

    run(["blockMesh"], case, case / "log.blockMesh")


def foam_list(path: Path) -> tuple[int, str]:
    """The size of the list in an OpenFOAM file and the text after its '('."""
    text = path.read_text()
    header_end = text.index("}", text.index("FoamFile"))
    match = re.compile(r"^(\d+)\s*\(", re.M).search(text, header_end)
    if match is None:
        raise RuntimeError(f"No list in {path}")
    return int(match.group(1)), text[match.end():]


def cell_polygons(case: Path) -> list[list[tuple[float, float]]]:
    """The x-y vertices of every cell, from its face on the back plane."""
    mesh = case / "constant" / "polyMesh"

    count, body = foam_list(mesh / "points")
    points = [
        [float(v) for v in item.split()]
        for item in re.findall(r"\(([^()]*)\)", body)[:count]
    ]
    count, body = foam_list(mesh / "faces")
    faces = [
        [int(v) for v in item.split()]
        for item in re.findall(r"\d+\(([^()]*)\)", body)[:count]
    ]
    count, body = foam_list(mesh / "owner")
    owner = [int(v) for v in body.split()[:count]]

    text = (mesh / "boundary").read_text()
    block = re.search(r"frontAndBack\s*\{([^}]*)\}", text)
    if block is None:
        raise RuntimeError(f"No frontAndBack patch in {mesh / 'boundary'}")
    n_faces = int(re.search(r"nFaces\s+(\d+);", block.group(1)).group(1))
    start = int(re.search(r"startFace\s+(\d+);", block.group(1)).group(1))

    z_min = min(point[2] for point in points)
    polygons = {}
    for face in range(start, start + n_faces):
        vertices = [points[i] for i in faces[face]]
        if all(abs(vertex[2] - z_min) < 1e-9 for vertex in vertices):
            polygons[owner[face]] = [(v[0], v[1]) for v in vertices]
    if sorted(polygons) != list(range(len(polygons))):
        raise RuntimeError(f"Not one back face per cell in {mesh}")
    return [polygons[cell] for cell in range(len(polygons))]


def exact_cell_average(
    polygon: list[tuple[float, float]], a: float, b: float
) -> tuple[float, tuple[float, float, float]]:
    """Area and exact (u, v, p) averaged over a quadrilateral cell."""
    if len(polygon) != 4:
        raise RuntimeError(f"Expected a quadrilateral cell, got {polygon}")
    (x0, y0), (x1, y1), (x2, y2), (x3, y3) = polygon

    area = 0.0
    totals = [0.0, 0.0, 0.0]
    for xi, w_xi in GAUSS:
        for eta, w_eta in GAUSS:
            # The bilinear map from [-1, 1]^2 and its Jacobian
            n0 = 0.25*(1 - xi)*(1 - eta)
            n1 = 0.25*(1 + xi)*(1 - eta)
            n2 = 0.25*(1 + xi)*(1 + eta)
            n3 = 0.25*(1 - xi)*(1 + eta)
            x = n0*x0 + n1*x1 + n2*x2 + n3*x3
            y = n0*y0 + n1*y1 + n2*y2 + n3*y3
            dx_dxi = 0.25*((1 - eta)*(x1 - x0) + (1 + eta)*(x2 - x3))
            dy_dxi = 0.25*((1 - eta)*(y1 - y0) + (1 + eta)*(y2 - y3))
            dx_deta = 0.25*((1 - xi)*(x3 - x0) + (1 + xi)*(x2 - x1))
            dy_deta = 0.25*((1 - xi)*(y3 - y0) + (1 + xi)*(y2 - y1))
            weight = w_xi*w_eta*abs(dx_dxi*dy_deta - dx_deta*dy_dxi)

            area += weight
            for i, value in enumerate(exact_solution(x, y, a, b)):
                totals[i] += weight*value
    return area, (totals[0]/area, totals[1]/area, totals[2]/area)


def read_internal(path: Path) -> list[list[float]]:
    text = path.read_text()
    start = text.index("internalField")
    open_paren = text.index("(", text.index("\n", start))
    count = int(text[start:open_paren].split()[-1])
    body = text[open_paren + 1:]
    if "List<vector>" in text[start:open_paren]:
        values = re.findall(r"\(([^()]*)\)", body)[:count]
        return [[float(v) for v in item.split()] for item in values]
    return [[float(v)] for v in body.split()[:count]]


def time_directory(case: Path, time: float) -> Path:
    for entry in case.iterdir():
        try:
            if abs(float(entry.name) - time) < 1e-9*max(1.0, time):
                return entry
        except ValueError:
            continue
    raise RuntimeError(f"No time directory {time} in {case}")


def errors(case: Path) -> dict:
    """Area-weighted L2 and maximum errors of U and of p (up to a constant)."""
    a, b = coefficients(read_properties(case))
    polygons = cell_polygons(case)
    result = time_directory(case, END_TIME)
    u = read_internal(result / "U")
    p = read_internal(result / "p")

    areas = []
    u_errors = []
    p_diff = []
    for polygon, ui, pi in zip(polygons, u, p):
        area, (ue, ve, pe) = exact_cell_average(polygon, a, b)
        areas.append(area)
        u_errors.append(math.hypot(ui[0] - ue, ui[1] - ve))
        p_diff.append(pi[0] - pe)

    total = sum(areas)
    mean = sum(w*d for w, d in zip(areas, p_diff))/total
    p_errors = [abs(d - mean) for d in p_diff]
    return {
        "nCells": len(polygons),
        "U_L2": math.sqrt(sum(w*e*e for w, e in zip(areas, u_errors))/total),
        "p_L2": math.sqrt(sum(w*e*e for w, e in zip(areas, p_errors))/total),
        "U_Linf": max(u_errors),
        "p_Linf": max(p_errors),
    }


def observed_orders(n_cells: list[int], values: list[float]) -> list[float]:
    orders = []
    for i in range(1, len(values)):
        # A zero or non-finite error gives no order, and so a failure
        finite = math.isfinite(values[i - 1]) and math.isfinite(values[i])
        if not (finite and values[i - 1] > 0 and values[i] > 0):
            orders.append(math.nan)
            continue
        orders.append(
            math.log(values[i - 1]/values[i])
            /(0.5*math.log(n_cells[i]/n_cells[i - 1]))
        )
    return orders


def run_study(study: str, configs: list[str], levels: list[int]) -> list[dict]:
    rows = []
    for config in configs:
        for level in levels:
            case = WORK / study / f"{config}.{level}"
            print(f"Running {study} {config} level {level}", flush=True)
            prepare_case(case, study, config, level)
            log = case / "log.solids4Foam"
            run(["solids4Foam"], case, log)
            # The solver stops on a failed Newton solve with the default
            # stopOnPetscError, but check the log in case it does not
            if "Nonlinear solve converged" not in log.read_text():
                raise RuntimeError(
                    f"the Newton solve did not converge in {case}; see {log}"
                )
            rows.append(
                {"study": study, "config": config, "level": level,
                 **errors(case)}
            )
    return rows


def report(study: str, configs: list[str], rows: list[dict]) -> bool:
    passed = True
    title = {
        "exactness": "Rigid rotation exactness check",
        "order": "Taylor-Couette order study, exact wall data",
        "wall": "Taylor-Couette order study, rotating wall data on the "
                "flat faces",
        "curvedWall": "Taylor-Couette order study, rotating wall data on "
                      "the cylinders",
    }[study]
    print(f"\n{title}")
    for config in configs:
        selected = [r for r in rows if r["config"] == config]
        n_cells = [r["nCells"] for r in selected]
        for field in ("U", "p"):
            values = [r[f"{field}_L2"] for r in selected]
            line = f"  {config:11s} {field} L2 " \
                + " ".join(f"{v:9.3e}" for v in values)
            if study == "exactness":
                ok = all(v < EXACTNESS_TOLERANCE for v in values)
                line += f"  [{'PASS' if ok else 'FAIL'}, expected below " \
                    + f"{EXACTNESS_TOLERANCE:g}]"
            else:
                expected = EXPECTED[study][config][0 if field == "U" else 1]
                orders = observed_orders(n_cells, values)
                ok = (
                    math.isfinite(orders[-1])
                    and orders[-1] >= expected - ORDER_TOLERANCE
                )
                line += "  order " + " ".join(f"{o:5.2f}" for o in orders) \
                    + f"  [{'PASS' if ok else 'FAIL'}, expected at least " \
                    + f"{expected}]"
            passed = passed and ok
            print(line)
    return passed


def write_csv(rows: list[dict]) -> Path:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    path = OUTPUT_ROOT / "taylor_couette_errors.csv"
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    studies = ["exactness", "order", "wall", "curvedWall"]
    parser.add_argument(
        "--studies", nargs="+", default=studies, choices=studies,
        help="studies to run",
    )
    parser.add_argument(
        "--configs", nargs="+", choices=list(CONFIGS),
        help="residual configurations to run (default: per study)",
    )
    parser.add_argument(
        "--levels", nargs="+", type=int,
        help="mesh levels: 2^L cells across the gap, 10*4^L cells in all",
    )
    args = parser.parse_args()

    WORK.mkdir(parents=True, exist_ok=True)
    run(["./Allwmake"], TUTORIAL / "src", WORK / "log.Allwmake")

    rows = []
    passed = True
    for study in args.studies:
        levels = sorted(args.levels or DEFAULT_LEVELS[study])
        if study != "exactness" and len(levels) < 2:
            parser.error("at least two levels are needed for an order")
        configs = args.configs or DEFAULT_CONFIGS[study]
        study_rows = run_study(study, configs, levels)
        rows += study_rows
        passed = report(study, configs, study_rows) and passed

    print(f"\nErrors written to {write_csv(rows)}")
    print("\nOverall result:", "PASSED" if passed else "FAILED")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
