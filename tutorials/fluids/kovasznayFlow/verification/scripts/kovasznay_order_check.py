#!/usr/bin/env python3
"""Verification of the high-order newtonIcoFluid residual with convection.

Both studies solve the steady Navier-Stokes equations on uniform meshes of
the tutorial domain [-0.5, 1] x [-0.5, 1.5], with the exact velocity on every
boundary, and compare the computed cell values with the exact cell averages.
The pressure is compared up to a constant.

- exactness: the plane stagnation-point flow u = x, v = -y, with the pressure
  p = -(x^2 + y^2)/2. The velocity is linear and the pressure quadratic, so a
  k-exact residual with k >= 2 reproduces them to round-off on any mesh. The
  check passes when the errors are below EXACTNESS_TOLERANCE on every mesh.
- order: the Kovasznay flow at Re = 40. The observed order of the L2 error
  between the two finest meshes must be at least the expected order (see
  EXPECTED) minus ORDER_TOLERANCE.

The studies run the second-order residual (secondOrder) and the k-exact
residual with polynomialOrder 2 or 3 (k2, k3). The exactness check runs k3
by default and the order study secondOrder and k3.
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

# The domain and the end time of the one steady step
X0, X1, Y0, Y1 = -0.5, 1.0, -0.5, 1.5
END_TIME = 1.0

EXACTNESS_TOLERANCE = 1e-9
ORDER_TOLERANCE = 0.2

# Configurations: name -> polynomial order (0 for the second-order residual)
CONFIGS = {"secondOrder": 0, "k2": 2, "k3": 3}

# Minimum orders of the order study: (velocity, pressure). With k = 3 the
# pressure error is O(h^3) in the cells next to the left and right
# boundaries, where the exact pressure has a non-zero normal gradient, and
# fourth order elsewhere, so its L2 norm tends to order 3.5. This is a
# limitation of the high-order boundary treatment (issue #868); raise the
# pressure order to 4 when it is fixed. The k = 3 velocity is still
# approaching fourth order on the default meshes (3.39, 3.63 and 3.83
# between successive levels, 3.96 on the next one), so it is held to 3.5
# too, which leaves room for other compilers and PETSc versions
EXPECTED = {"secondOrder": (2, 2), "k2": (2, 2), "k3": (3.5, 3.5)}

DEFAULT_CONFIGS = {"exactness": ["k3"], "order": ["secondOrder", "k3"]}

# Level L has n = 2^L cells per 0.5 m, so 3n x 4n cells and h = 0.5/n
DEFAULT_LEVELS = {"exactness": [1, 2, 3], "order": [2, 3, 4, 5]}

# The exact normal pressure gradient of the stagnation-point flow on each
# patch, -(x n_x + y n_y), which is uniform on each patch
STAGNATION_PRESSURE_GRADIENT = {
    "left": -0.5, "right": -1.0, "bottom": -0.5, "top": -1.5,
}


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


def reynolds_number(case: Path) -> float:
    """1/nu, with nu from constant/transportProperties."""
    path = case / "constant" / "transportProperties"
    match = re.search(r"^\s*nu\s[^;]*?(\S+)\s*;", path.read_text(), re.M)
    if match is None:
        raise RuntimeError(f"No nu entry in {path}")
    return 1/float(match.group(1))


def cells_per_half_metre(level: int) -> int:
    return 2**level


def prepare_case(case: Path, study: str, config: str, level: int) -> None:
    if case.exists():
        shutil.rmtree(case)
    case.mkdir(parents=True)
    for name in ("constant", "system", "0.orig"):
        shutil.copytree(TUTORIAL / name, case / name)
    shutil.copytree(case / "0.orig", case / "0")

    n = cells_per_half_metre(level)
    block_mesh = case / "system" / "blockMeshDict"
    substitute(block_mesh, r"^nx\s+\d+;", f"nx      {3*n};", 1)
    substitute(block_mesh, r"^ny\s+\d+;", f"ny      {4*n};", 1)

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
        substitute(case / "0" / "U", r"solution(\s+)kovasznay;",
                   r"solution\g<1>stagnationPoint;", 1)
        p_field = case / "0" / "p"
        for patch, gradient in STAGNATION_PRESSURE_GRADIENT.items():
            substitute(
                p_field,
                rf"(^\s*{patch}\s*\{{[^}}]*?gradient\s+uniform\s+)[^;]+;",
                rf"\g<1>{gradient!r};", 1,
            )

    run(["blockMesh"], case, case / "log.blockMesh")
    run(["postProcess", "-func", "writeCellCentres", "-time", "0"],
        case, case / "log.writeCellCentres")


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


def average(f, a: float, b: float) -> float:
    """Exact average over [a, b] of f, given as its antiderivative."""
    return (f(b) - f(a))/(b - a)


def exact_cell_averages(
    study: str, centre: list[float], h: float, Re: float
) -> tuple[float, float, float]:
    """Exact (u, v, p) averaged over the square cell of side h at centre."""
    x1, x2 = centre[0] - 0.5*h, centre[0] + 0.5*h
    y1, y2 = centre[1] - 0.5*h, centre[1] + 0.5*h

    if study == "exactness":
        xc, yc = centre[0], centre[1]
        p = -0.5*(xc**2 + yc**2 + h**2/6)
        return xc, -yc, p

    two_pi = 2*math.pi
    lam = 0.5*Re - math.sqrt(0.25*Re**2 + two_pi**2)
    exp_x = average(lambda x: math.exp(lam*x)/lam, x1, x2)
    exp_2x = average(lambda x: math.exp(2*lam*x)/(2*lam), x1, x2)
    cos_y = average(lambda y: math.sin(two_pi*y)/two_pi, y1, y2)
    sin_y = average(lambda y: -math.cos(two_pi*y)/two_pi, y1, y2)
    u = 1 - exp_x*cos_y
    v = lam/two_pi*exp_x*sin_y
    p = 0.5*(1 - exp_2x)
    return u, v, p


def errors(case: Path, study: str, level: int) -> tuple[float, float]:
    """L2 errors of U and of p (up to a constant), uniform cell volumes."""
    centres = read_internal(case / "0" / "C")
    result = time_directory(case, END_TIME)
    u = read_internal(result / "U")
    p = read_internal(result / "p")
    h = 0.5/cells_per_half_metre(level)
    Re = reynolds_number(case)

    u_sum = 0.0
    p_diff = []
    for centre, ui, pi in zip(centres, u, p):
        ue, ve, pe = exact_cell_averages(study, centre, h, Re)
        u_sum += (ui[0] - ue)**2 + (ui[1] - ve)**2
        p_diff.append(pi[0] - pe)
    mean = sum(p_diff)/len(p_diff)
    u_error = math.sqrt(u_sum/len(centres))
    p_error = math.sqrt(sum((d - mean)**2 for d in p_diff)/len(p_diff))
    return u_error, p_error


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
            u_error, p_error = errors(case, study, level)
            n = cells_per_half_metre(level)
            rows.append(
                {
                    "study": study,
                    "config": config,
                    "level": level,
                    "nCells": 12*n*n,
                    "U_L2": u_error,
                    "p_L2": p_error,
                }
            )
    return rows


def report(study: str, configs: list[str], rows: list[dict]) -> bool:
    passed = True
    title = {
        "exactness": "Stagnation-point flow exactness check",
        "order": "Kovasznay flow order study",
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
                expected = EXPECTED[config][0 if field == "U" else 1]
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
    path = OUTPUT_ROOT / "kovasznay_errors.csv"
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--studies", nargs="+", default=["exactness", "order"],
        choices=["exactness", "order"], help="studies to run",
    )
    parser.add_argument(
        "--configs", nargs="+", choices=list(CONFIGS),
        help="residual configurations to run (default: per study)",
    )
    parser.add_argument(
        "--levels", nargs="+", type=int,
        help="mesh levels: 3*2^L x 4*2^L cells",
    )
    args = parser.parse_args()

    WORK.mkdir(parents=True, exist_ok=True)
    run(["./Allwmake"], TUTORIAL / "src", WORK / "log.Allwmake")

    rows = []
    passed = True
    for study in args.studies:
        levels = sorted(args.levels or DEFAULT_LEVELS[study])
        if study == "order" and len(levels) < 2:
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
