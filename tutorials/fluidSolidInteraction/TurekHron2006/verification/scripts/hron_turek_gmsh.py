"""FSI3 verification study on the Gmsh mesh family (levels 1-3).

Run through Allverify. Each level is a copy of the case in
verification/gmsh/case on a fluid mesh generated with Gmsh by
verification/gmsh/fsi3_gmsh_mesh.py; the quasi-monolithic coupling takes its
coupling, fluid and solid settings from the *.monolithic files of the
tutorial. The analysis is that of fsi3_gmsh_analysis.py, which needs numpy.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import hron_turek_verification as base

GMSH_DIR = base.VERIFICATION / "gmsh"
# Monolithic files of the tutorial that the case keeps its own versions of:
# the pseudo-solid fluid mesh motion of the Gmsh case, which also writes the
# restart fields
MONOLITHIC_KEPT = {"0/fluid/D", "0/fluid/pointD", "0/fluid/pointDisplacement",
                   "constant/fluid/dynamicMeshDict",
                   "constant/fluid/mechanicalProperties",
                   "constant/fluid/solidProperties"}
TEMPLATE = GMSH_DIR / "case"
MESH_ROOT = base.WORK_ROOT / "gmsh_meshes"

# QoIs of the study, their units and display scales, and the matching
# Featflow reference entries of the FSI3 specification
QOIS = (
    ("ux_midrange", "mm", 1e3, "ux_mean"),
    ("ux_amplitude", "mm", 1e3, "ux_amplitude"),
    ("uy_amplitude", "mm", 1e3, "uy_amplitude"),
    ("frequency", "Hz", 1.0, "uy_frequency"),
    ("drag_midrange", "N/m", 1.0, "drag_mean"),
    ("drag_amplitude", "N/m", 1.0, "drag_amplitude"),
    ("lift_amplitude", "N/m", 1.0, "lift_amplitude"),
)

FOAM_HEADER = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      {0};
}}

"""


def run_command(command: list[str], cwd: Path, log: str) -> None:
    with (cwd / log).open("w") as handle:
        result = subprocess.run(command, cwd=cwd, stdout=handle,
                                stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        base.fail(f"{' '.join(command)} failed; see {cwd / log}")


# ---------------------------------------------------------------------------
# Build requirements
# ---------------------------------------------------------------------------

def solids4foam_library() -> Path | None:
    """The libsolids4FoamModels that solids4Foam loads, if it can be found.

    ldd gives the library the dynamic linker resolves; otherwise, e.g. on
    macOS, the OpenFOAM library directories are searched in order.
    """
    solver = shutil.which("solids4Foam")
    if solver and shutil.which("ldd"):
        result = subprocess.run(["ldd", solver], capture_output=True, text=True)
        match = re.search(r"libsolids4FoamModels\S*\s+=>\s+(\S+)", result.stdout)
        if match and Path(match.group(1)).is_file():
            return Path(match.group(1))
    for name in ("FOAM_USER_LIBBIN", "FOAM_MODULE_LIBBIN", "FOAM_SITE_LIBBIN",
                 "FOAM_LIBBIN"):
        for suffix in (".so", ".dylib"):
            if os.environ.get(name):
                path = Path(os.environ[name]) / f"libsolids4FoamModels{suffix}"
                if path.is_file():
                    return path
    return None


def check_build() -> None:
    """Fail early on a build that cannot run the case.

    The case needs OpenFOAM.com (the solids4foamSolidModel mesh motion) and
    the PETSc SNES solution of meshMotionTotalDisplacement, which is
    compiled only with PETSc. Without it, the case stops at
    the first mesh-motion solve.
    """
    version = os.environ.get("WM_PROJECT_VERSION", "")
    if not version.startswith("v"):
        base.fail("The Gmsh family needs OpenFOAM.com (e.g. v2512); "
                  f"WM_PROJECT_VERSION is '{version}'")
    library = solids4foam_library()
    if library is None:
        print("WARNING: libsolids4FoamModels not found; the PETSc SNES "
              "mesh-motion support is not checked")
    elif b"on the current mesh using " not in library.read_bytes():
        base.fail(f"{library} has no PETSc SNES solution of "
                  "meshMotionTotalDisplacement, which the Gmsh family needs "
                  "(solids4foam built with PETSc)")


# ---------------------------------------------------------------------------
# Meshes
# ---------------------------------------------------------------------------

def gmsh_version() -> str:
    sys.path.insert(0, str(GMSH_DIR))
    from fsi3_gmsh_mesh import gmsh_executable
    result = subprocess.run([gmsh_executable(), "--version"],
                            capture_output=True, text=True)
    output = (result.stdout + result.stderr).strip().splitlines()
    return output[-1] if output else "unknown"


def fix_boundary(path: Path) -> None:
    """frontAndBackPlanes empty, and the physicalType entries removed."""
    text = path.read_text()
    text, count = re.subn(r"(frontAndBackPlanes\s*\{[^}]*?type\s+)\w+;",
                          r"\1empty;", text)
    if count != 1:
        base.fail(f"frontAndBackPlanes not found in {path}")
    text = re.sub(r"\s*physicalType\s+\w+;", "", text)
    path.write_text(text)


def mesh_cells(log: Path) -> int:
    match = re.search(r"^\s+cells:\s+(\d+)", log.read_text(), re.MULTILINE)
    if not match:
        base.fail(f"No cell count in {log}")
    return int(match.group(1))


def generate_mesh(level: int, spec: dict) -> dict:
    """Generate, or reuse, the fluid mesh of a level."""
    directory = MESH_ROOT / f"L{level}"
    points = directory / "constant/polyMesh/points"
    check_log = directory / "log.checkMesh"
    if not (points.is_file() and check_log.is_file()
            and "Mesh OK" in check_log.read_text()):
        if directory.exists():
            shutil.rmtree(directory)
        directory.mkdir(parents=True)
        for command in ("gmshToFoam", "checkMesh"):
            if not base.command_exists(command):
                base.fail(f"Required executable '{command}' is unavailable")
        version = gmsh_version()
        print(f"Gmsh level {level}: generating with Gmsh {version}")
        (directory / "gmsh_version.txt").write_text(version + "\n")
        run_command([sys.executable, str(GMSH_DIR / "fsi3_gmsh_mesh.py"),
                     "--level", str(level), "--out", "."],
                    directory, "log.fsi3_gmsh_mesh")
        run_command([sys.executable, str(GMSH_DIR / "extrude_msh.py"),
                     "mesh2d.msh", "mesh.msh",
                     "--dz", f"{spec['thickness_m']:g}"],
                    directory, "log.extrude_msh")
        (directory / "system").mkdir()
        (directory / "system/controlDict").write_text(
            FOAM_HEADER.format("controlDict")
            + "application gmshToFoam;\nstartFrom startTime;\nstartTime 0;\n"
            "stopAt endTime;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\n"
            "writeInterval 1;\n")
        (directory / "system/fvSchemes").write_text(
            FOAM_HEADER.format("fvSchemes")
            + "ddtSchemes\n{\n    default Euler;\n}\n"
            "gradSchemes\n{\n    default Gauss linear;\n}\n"
            "divSchemes\n{\n    default none;\n}\n"
            "laplacianSchemes\n{\n    default Gauss linear corrected;\n}\n"
            "interpolationSchemes\n{\n    default linear;\n}\n"
            "snGradSchemes\n{\n    default corrected;\n}\n")
        (directory / "system/fvSolution").write_text(
            FOAM_HEADER.format("fvSolution") + "solvers\n{\n}\n")
        run_command(["gmshToFoam", "mesh.msh"], directory, "log.gmshToFoam")
        fix_boundary(directory / "constant/polyMesh/boundary")
        run_command(["checkMesh", "-noFunctionObjects"], directory,
                    "log.checkMesh")
        if "Mesh OK" not in check_log.read_text():
            base.fail(f"checkMesh failed for Gmsh level {level}; see {check_log}")
    gmsh = spec["gmsh"]
    index = gmsh["levels"].index(level)
    md5 = hashlib.md5(points.read_bytes()).hexdigest()
    cells = mesh_cells(check_log)
    version_file = directory / "gmsh_version.txt"
    info = {
        "directory": directory,
        "md5": md5,
        "cells": cells,
        "gmsh_version": (version_file.read_text().strip()
                         if version_file.is_file() else "unknown"),
        "recorded_mesh": md5 == gmsh["pointsMd5"][index],
    }
    if not info["recorded_mesh"]:
        print(f"WARNING: Gmsh level {level} differs from the recorded mesh "
              f"(points md5 {md5}, {cells} cells; recorded "
              f"{gmsh['pointsMd5'][index]}, {gmsh['fluidCells'][index]} cells, "
              f"Gmsh {gmsh['gmshVersion']}). The recorded values are not "
              "compared.")
    return info


# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------

def solid_divisions(path: Path, divisions: list[int]) -> None:
    n1, n2, ny = divisions
    text = path.read_text()
    for vertices, nx in (("0 1 4 5 6 7 10 11", n1), ("1 2 3 4 7 8 9 10", n2)):
        text, count = re.subn(
            rf"(hex \({vertices}\) )\(\d+ \d+ 1\)", rf"\g<1>({nx} {ny} 1)", text
        )
        if count != 1:
            base.fail(f"Block ({vertices}) not found in {path}")
    path.write_text(text)


def select_monolithic(case: Path) -> None:
    """Use the quasi-monolithic coupling of the tutorial's *.monolithic files.

    The coupling, fluid and solid settings are copied from the tutorial,
    except the fluid mesh motion (MONOLITHIC_KEPT). The fluid and solid
    models write the fields a restart needs, and the mesh-motion Krylov
    tolerance is that of the partitioned case.
    """
    for source in sorted(base.TUTORIAL.glob("*/**/*.monolithic")):
        relative = source.relative_to(base.TUTORIAL).with_suffix("")
        if relative.parts[0] not in ("0", "constant", "system") \
                or relative.as_posix() in MONOLITHIC_KEPT:
            continue
        target = case / relative
        if target.is_symlink():
            target.unlink()
        shutil.copyfile(source, target)
    properties = case / "constant/solid/solidProperties"
    text, count = re.subn(r'(Coeffs"?\s*\{)', r"\1\n    restart yes;",
                          properties.read_text(), count=1)
    if count != 1:
        base.fail(f"No solid model coefficients in {properties}")
    properties.write_text(text)
    solution = case / "system/fluid/fvSolution"
    text, count = re.subn(r"(\n    D\b[^{]*\{[^}]*?ksp_type lgmres;)",
                          r'\1\n            ksp_rtol "1e-2";',
                          solution.read_text(), count=1)
    if count != 1:
        base.fail(f"No fluid mesh-motion (D) solver in {solution}")
    solution.write_text(text)


def prepare_case(name: str, level: int, mesh: dict, cores: int,
                 end_time: float, write_interval: int | None,
                 spec: dict, coupling: str) -> Path:
    gmsh = spec["gmsh"]
    index = gmsh["levels"].index(level)
    delta_t = gmsh["deltaTs"][index]
    case = base.WORK_ROOT / name
    if case.exists():
        shutil.rmtree(case)
    shutil.copytree(TEMPLATE, case)
    shutil.copytree(mesh["directory"] / "constant/polyMesh",
                    case / "constant/fluid/polyMesh")
    # The partitioned couplings start with the Dirichlet-Neumann conditions
    # and the IQN-ILS dictionary; the flag is rigid until the coupling starts
    if coupling == "monolithic":
        select_monolithic(case)
    else:
        shutil.copyfile(case / "constant/fsiProperties.iqnils",
                        case / "constant/fsiProperties")

    control = case / "system/controlDict"
    base.replace_entry(control, "deltaT", f"{delta_t:.8g}")
    base.replace_entry(control, "endTime", f"{end_time:.8g}")
    interval = write_interval or round(gmsh["writeEvery"] / delta_t)
    base.replace_entry(control, "writeInterval", str(interval))

    solid_divisions(case / "system/solid/blockMeshDict",
                    gmsh["solidDivisions"][index])
    for dictionary in (case / "system/decomposeParDict",
                       case / "system/fluid/decomposeParDict",
                       case / "system/solid/decomposeParDict"):
        base.replace_entry(dictionary, "numberOfSubdomains", str(cores))

    run_command(["blockMesh", "-region", "solid"], case, "log.blockMesh.solid")
    if cores > 1:
        for region in ("fluid", "solid"):
            run_command(["decomposePar", "-region", region], case,
                        f"log.decomposePar.{region}")
    (case / "gmsh_setup.txt").write_text(
        f"level {level}\ndeltaT {delta_t:.8g}\n"
        f"solid {'+'.join(map(str, gmsh['solidDivisions'][index][:2]))} x "
        f"{gmsh['solidDivisions'][index][2]}\n"
        f"fluid cells {mesh['cells']}\nfluid points md5 {mesh['md5']}\n"
        f"Gmsh {mesh['gmsh_version']}\ncores {cores}\n"
    )
    return case


def case_mesh(case: Path, level: int, spec: dict) -> dict:
    """The identity of the fluid mesh of a prepared case."""
    gmsh = spec["gmsh"]
    index = gmsh["levels"].index(level)
    points = case / "constant/fluid/polyMesh/points"
    setup = case / "gmsh_setup.txt"
    match = re.search(r"^fluid cells (\d+)", setup.read_text(), re.MULTILINE)
    if not (points.is_file() and match):
        base.fail(f"{case} has no Gmsh mesh record; prepare it afresh")
    md5 = hashlib.md5(points.read_bytes()).hexdigest()
    return {"md5": md5, "cells": int(match.group(1)),
            "recorded_mesh": md5 == gmsh["pointsMd5"][index]}


def time_directories(case: Path) -> list[float]:
    root = case / "processor0" if (case / "processor0").is_dir() else case
    times = []
    for path in root.iterdir():
        if path.is_dir() and re.fullmatch(r"[-+0-9.eE]+", path.name):
            times.append(float(path.name))
    return sorted(times)


def time_name(case: Path, value: float) -> str:
    root = case / "processor0" if (case / "processor0").is_dir() else case
    for path in root.iterdir():
        if (path.is_dir() and re.fullmatch(r"[-+0-9.eE]+", path.name)
                and math.isclose(float(path.name), value, abs_tol=1e-9)):
            return path.name
    base.fail(f"No time directory {value:g} in {root}")


def final_time(case: Path) -> float | None:
    """The last time of the latest solver log, if that run completed."""
    logs = sorted(case.glob("log.solids4Foam*"), key=lambda p: p.stat().st_mtime)
    if not logs:
        return None
    text = logs[-1].read_text(errors="replace")
    times = re.findall(r"^Time = ([-+0-9.eE]+)", text, re.MULTILINE)
    if not times or not re.search(r"^End\s*$", text, re.MULTILINE):
        return None
    return float(times[-1])


def last_step(stop: float, delta_t: float) -> int:
    """The index of the step at which a run to stop ends.

    The end time need not be a multiple of the time step (level 2): OpenFOAM
    stops at the first step within half a step of it.
    """
    return math.ceil(stop/delta_t - 0.5 - 1e-6)


def last_run_completed(case: Path, end_time: float) -> bool:
    time = final_time(case)
    delta_t = base.dictionary_scalar(case / "system/controlDict", "deltaT")
    return time is not None and time >= end_time - 0.5*delta_t - 1e-9


def set_robin_conditions(case: Path, time: str) -> None:
    """Switch the fluid plate conditions at a written time to Robin.

    The fields may be binary: only the ASCII patch entries before the first
    value are edited. The Robin pressure keeps the acceleration-only form
    (viscousTerm no), as in the recorded runs.
    """
    directories = sorted(case.glob(f"processor*/{time}")) or [case / time]
    for directory in directories:
        for field, condition, extra in (
            ("p", b"elasticWallPressure", b"\n        viscousTerm     no;"),
            ("U", b"elasticWallVelocity", b""),
        ):
            path = directory / "fluid" / field
            data = path.read_bytes()
            match = re.search(rb"\n\s*plate\s*\{\s*type\s+\w+;", data)
            if not match:
                base.fail(f"No plate entry in {path}")
            entry_end = re.compile(rb"\n\s*(value|gradient|refValue)\s")
            rest = entry_end.search(data, match.end())
            stop = rest.start() if rest else match.end()
            header = re.sub(rb"\n\s*viscousTerm\s+\w+;", b"",
                            data[match.end():stop])
            head = re.sub(rb"(type\s+)\w+;", rb"\g<1>" + condition + b";",
                          data[match.start():match.end()])
            path.write_bytes(data[:match.start()] + head + extra + header
                             + data[stop:])


def run_solver(case: Path, cores: int, log: str) -> None:
    command = ["solids4Foam"]
    if cores > 1:
        command = ["mpirun", "-np", str(cores), "solids4Foam", "-parallel"]
    print(f"{case.name}: {' '.join(command)} > {log}")
    with (case / log).open("w") as handle:
        result = subprocess.run(command, cwd=case, stdout=handle,
                                stderr=subprocess.STDOUT, text=True)
    text = (case / log).read_text(errors="replace")
    if result.returncode or re.search(
        r"FOAM FATAL|FOAM aborting|PRTE ERROR|^ERROR$", text, re.MULTILINE
    ):
        base.fail(f"{case.name} failed; see {case / log}")


def run_segment(case: Path, cores: int, stop: float,
                write_at_end: bool = False) -> None:
    """Run from the latest time to stop, keeping the earlier residuals.

    With write_at_end, the fields are written only at the last time step,
    which need not be a regular checkpoint.
    """
    control = case / "system/controlDict"
    base.replace_entry(control, "endTime", f"{stop:.8g}")
    interval = None
    if write_at_end:
        interval = control.read_text()
        delta_t = base.dictionary_scalar(control, "deltaT")
        base.replace_entry(control, "writeInterval",
                           str(last_step(stop, delta_t)))
    times = time_directories(case)
    start = times[-1] if times else 0.0
    if start > 0:
        residuals = case / "postProcessing/fsiResiduals.dat"
        archive = residuals.with_name(f"fsiResiduals.dat.upto_{start:.8g}")
        if residuals.is_file():
            if archive.is_file():
                # A retry from the same checkpoint: keep both attempts, the
                # later rows last, so that they take precedence
                lines = residuals.read_text().splitlines(keepends=True)[1:]
                with archive.open("a") as handle:
                    handle.writelines(lines)
                residuals.unlink()
            else:
                residuals.rename(archive)
        log = f"log.solids4Foam.from{start:.8g}"
    else:
        log = "log.solids4Foam"
    try:
        run_solver(case, cores, log)
    finally:
        if interval is not None:
            control.write_text(interval)
    if not last_run_completed(case, stop):
        base.fail(f"{case.name} did not reach t = {stop:g}; see {case / log}")


def run_case(case: Path, coupling: str, end_time: float, spec: dict) -> int:
    """Run, continue or reuse a prepared case; return its rank count."""
    cores = len(list(case.glob("processor*"))) or 1
    if last_run_completed(case, end_time):
        print(f"{case.name}: reusing the completed run")
        return cores
    switched = case / "robin_switched.txt"
    if coupling == "robin" and not switched.is_file():
        start = spec["gmsh"]["couplingStartTime"]
        delta_t = base.dictionary_scalar(case / "system/controlDict", "deltaT")
        times = time_directories(case)
        if not times or times[-1] < start - 0.5*delta_t - 1e-9:
            # The IQN-ILS case to the coupling start, written at its last step
            run_segment(case, cores, start, write_at_end=True)
            times = time_directories(case)
        if not abs(times[-1] - start) < 0.5*delta_t + 1e-9:
            base.fail(f"{case.name} has no state at the coupling start without "
                      "the Robin conditions; prepare it afresh")
        set_robin_conditions(case, time_name(case, times[-1]))
        shutil.copyfile(case / "constant/fsiProperties.robin",
                        case / "constant/fsiProperties")
        switched.write_text(
            f"Robin-Neumann conditions from t = {times[-1]:.10g}\n")
    run_segment(case, cores, end_time)
    return cores


# ---------------------------------------------------------------------------
# Study
# ---------------------------------------------------------------------------

def load_analysis():
    try:
        import fsi3_gmsh_analysis
    except ImportError as error:
        base.fail(f"The Gmsh-family analysis needs numpy ({error})")
    return fsi3_gmsh_analysis


def residual_rows(case: Path, delta_t: float) -> tuple[dict, list[str]]:
    """The last fsiResiduals.dat row of every time step, over all segments.

    The rows are keyed by the time-step index: a restart from a checkpoint
    written with fewer digits shifts the times of the repeated steps.
    """
    directory = case / "postProcessing"
    archives = sorted(directory.glob("fsiResiduals.dat.upto_*"),
                      key=lambda path: float(path.name.split("upto_")[1]))
    rows: dict[int, list[float]] = {}
    problems = []
    for path in archives + [directory / "fsiResiduals.dat"]:
        if not path.is_file():
            continue
        for line in path.read_text(errors="replace").splitlines():
            fields = line.split()
            if not fields or fields[0] == "Time":
                continue
            try:
                values = [float(value) for value in fields]
            except ValueError:
                values = [math.nan]
            steps = values[0]/delta_t
            if (len(values) < 3 or not math.isfinite(steps)
                    or abs(steps - round(steps)) > 0.01):
                problems.append(f"invalid row in {path.name}: {' '.join(fields)}")
                continue
            rows[round(steps)] = values
    return rows, problems


def monolithic_check(case: Path, spec: dict) -> tuple[dict, list[str]]:
    """Check every coupled step of a quasi-monolithic run, over all segments.

    Each coupled step must be recorded once in the solver logs, with a
    converged Newton (PETSc SNES) solution of the coupled system; the
    iterations are those of that solution.
    """
    delta_t = base.dictionary_scalar(case / "system/controlDict", "deltaT")
    start = base.dictionary_scalar(case / "constant/fsiProperties",
                                   "couplingStartTime")
    end = final_time(case)
    first = max(math.floor((start - 1e-9)/delta_t) + 1, 1)
    last = last_step(end, delta_t)
    solves: dict[int, tuple[str, int]] = {}
    logs = sorted(case.glob("log.solids4Foam*"), key=lambda p: p.stat().st_mtime)
    pattern = re.compile(
        r"^Solving the monolithic momentum-continuity system.*?"
        r"^\s*Nonlinear solve (\w+) due to \w+ iterations (\d+)",
        re.MULTILINE | re.DOTALL)
    for log in logs:
        blocks = re.split(r"^Time = ([-+0-9.eE]+)\s*$",
                          log.read_text(errors="replace"), flags=re.MULTILINE)
        for time, block in zip(blocks[1::2], blocks[2::2]):
            match = pattern.search(block)
            if match:
                solves[round(float(time)/delta_t)] = (match.group(1),
                                                       int(match.group(2)))
    failures = []
    if last < first:
        failures.append("no coupled steps: the run ended before "
                        f"t = {start:.8g}")
    missing = [index for index in range(first, last + 1) if index not in solves]
    if missing:
        failures.append(f"{len(missing)} coupled step(s) without a coupled "
                        f"solution in the logs, the first at "
                        f"t = {missing[0]*delta_t:.8g}")
    steps = [solves[index] for index in range(first, last + 1)
             if index in solves]
    diverged = sum(1 for state, _ in steps if state != "converged")
    if diverged:
        failures.append(f"{diverged} coupled step(s) whose Newton solution "
                        "did not converge")
    iterations = [n for _, n in steps]
    summary = {"coupled_steps": len(steps),
               "iterations_mean": (sum(iterations)/len(iterations)
                                   if iterations else math.nan),
               "iterations_max": max(iterations, default=math.nan)}
    return summary, failures


def coupling_check(case: Path, coupling: str, spec: dict) -> tuple[dict, list[str]]:
    """Check every coupled step of the whole run, over all its segments.

    The coupling is enabled from the step that reaches couplingStartTime.
    Each coupled step must be recorded once, accepted below its nOuterCorr
    with the residual written to fsiResiduals.dat (the larger of the two
    measures) at or below its outerCorrTolerance; a Robin-Neumann step must
    also meet the Robin pressure and flux criteria (robinConvergenceState 1,
    or 2 for a stall within the tolerances).
    """
    delta_t = base.dictionary_scalar(case / "system/controlDict", "deltaT")
    start = spec["gmsh"]["couplingStartTime"]
    end = final_time(case)
    first = math.floor((start - 1e-9)/delta_t) + 1
    last = last_step(end, delta_t)
    rows, failures = residual_rows(case, delta_t)

    # The IQN-ILS limits apply up to the Robin switch, if any
    limits = []
    switch = math.inf
    if coupling == "robin":
        match = re.search(r"from t = ([-+0-9.eE]+)",
                          (case / "robin_switched.txt").read_text())
        switch = round(float(match.group(1))/delta_t)
    for name in ("iqnils", "robin"):
        properties = case / f"constant/fsiProperties.{name}"
        limits.append((base.dictionary_scalar(properties, "outerCorrTolerance"),
                       base.dictionary_scalar(properties, "nOuterCorr")))
    robin_properties = case / "constant/fsiProperties.robin"
    robin_tolerances = (
        base.dictionary_scalar(robin_properties, "robinPressureTolerance"),
        base.dictionary_scalar(robin_properties, "robinFluxTolerance"),
    )

    missing = [index for index in range(first, last + 1) if index not in rows]
    beyond = [index for index in rows if index > last]
    if missing:
        failures.append(f"{len(missing)} coupled step(s) missing from "
                        f"fsiResiduals.dat, the first at t = {missing[0]*delta_t:.8g}")
    if beyond:
        failures.append(f"{len(beyond)} fsiResiduals.dat row(s) beyond the end "
                        f"of the run, t = {end:.8g}")
    counts = {"at the iteration limit": 0, "with an invalid record": 0,
              "accepted with a residual above the tolerance": 0,
              "not meeting the Robin criteria": 0}
    iterations, robin_rows = [], []
    for index in range(first, last + 1):
        row = rows.get(index)
        if row is None:
            continue
        robin = index > switch
        tolerance, n_outer = limits[1 if robin else 0]
        n, residual = row[1], row[2]
        if not (math.isfinite(n) and n >= 1 and n == round(n)
                and math.isfinite(residual) and residual >= 0):
            counts["with an invalid record"] += 1
            continue
        iterations.append(n)
        if n >= n_outer:
            counts["at the iteration limit"] += 1
        if residual > tolerance*(1 + 1e-6):
            counts["accepted with a residual above the tolerance"] += 1
        if robin:
            # State 2 is a stall accepted within robinStallToleranceFactor
            # times the tolerances; the case sets the factor to 1, and the
            # recorded residuals must be within the tolerances in any case
            if not (len(row) >= 6 and row[5] in (1, 2)
                    and all(math.isfinite(v) and 0 <= v <= limit*(1 + 1e-6)
                            for v, limit in zip(row[3:5], robin_tolerances))):
                counts["not meeting the Robin criteria"] += 1
            else:
                robin_rows.append(row)
    failures += [f"{count} coupled step(s) {what}"
                 for what, count in counts.items() if count]
    if last < first:
        failures.append("no coupled steps: the run ended before the coupling "
                        "started")
    summary = {"coupled_steps": max(last - first + 1 - len(missing), 0),
               "iterations_mean": (sum(iterations)/len(iterations)
                                   if iterations else math.nan),
               "iterations_max": max(iterations, default=math.nan)}
    if coupling == "robin":
        summary["robin_pressure_residual_max"] = max(
            (row[3] for row in robin_rows), default=math.nan)
        summary["robin_flux_residual_max"] = max(
            (row[4] for row in robin_rows), default=math.nan)
    return summary, failures


def format_qoi(value: float, scale: float) -> str:
    return f"{scale * value:.5g}"


def gmsh_study(args: argparse.Namespace, spec: dict) -> bool:
    gmsh = spec["gmsh"]
    coupling = args.coupling
    check_build()
    levels = sorted({int(level) for level in args.levels.split(",")}
                    if args.levels else gmsh["defaultLevels"])
    for level in levels:
        if level not in gmsh["levels"]:
            base.fail(f"Unsupported Gmsh level {level}; choose from {gmsh['levels']}")
    end_time = args.end_time or gmsh["endTime"]
    if args.quick and not args.end_time:
        end_time = gmsh["quick"]["endTime"]
    t_end = gmsh["analysisEnd"]
    if not args.quick and not args.prepare_only and end_time < t_end:
        base.fail(f"The end time must be at least {t_end:g} s for the analysis")
    analysis = None if args.quick or args.prepare_only else load_analysis()
    # The quasi-monolithic coupling has no outer FSI iterations
    n_outer = 0 if coupling == "monolithic" else int(base.dictionary_scalar(
        TEMPLATE / f"constant/fsiProperties.{coupling}", "nOuterCorr"))

    rows = []
    sliding = []
    failures = []
    notes = []
    for level in levels:
        name = f"gmsh_{coupling}_L{level}"
        case = base.WORK_ROOT / name
        if not (args.reuse and (case / "gmsh_setup.txt").is_file()):
            mesh = generate_mesh(level, spec)
            cores = base.study_cores(args.cores, level, gmsh)
            case = prepare_case(name, level, mesh, cores, end_time,
                                args.write_interval, spec, coupling)
            print(f"{name}: prepared on {cores} rank(s) in {case}")
        if args.prepare_only:
            continue
        cores = run_case(case, coupling, end_time, spec)
        # The identity of the mesh the case was run on, not of the cache
        mesh = case_mesh(case, level, spec)
        row: dict = {"case": name, "coupling": coupling, "level": level,
                     "fluid_cells": mesh["cells"], "points_md5": mesh["md5"],
                     "recorded_mesh": mesh["recorded_mesh"],
                     "delta_t": gmsh["deltaTs"][gmsh["levels"].index(level)],
                     "cores": cores, "end_time": end_time}
        if coupling == "monolithic":
            summary, coupling_problems = monolithic_check(case, spec)
        else:
            summary, coupling_problems = coupling_check(case, coupling, spec)
        row.update(summary)
        failures += [f"{name}: {message}" for message in coupling_problems]
        if args.quick:
            rows.append(row)
            continue
        result = analysis.analyse(name, case, t_end, gmsh["periods"],
                                  gmsh["driftFrom"], n_outer)
        sensitivity = analysis.analyse(name, case, t_end, gmsh["periods"],
                                       gmsh["windowSensitivityFrom"], n_outer)
        row["window_start"], row["window_end"] = result["window"]
        for key, value in result.items():
            if isinstance(value, float) and not key.startswith(("drift_", "range_")):
                row[key] = value
        # The coupling statistics of the paper (2 s < t <= 6 s); the checks
        # above cover the whole run
        row.update(result["coupling_all"])
        if coupling == "monolithic":
            # Newton iterations of the coupled solution, over the whole run
            row["iter_mean"] = row["iterations_mean"]
            row["iter_max"] = row["iterations_max"]
        failures += [f"{name}: {key} is not finite" for key, *_ in QOIS
                     if not math.isfinite(row.get(key, math.nan))]
        for window in sensitivity["sliding"]:
            sliding.append({"level": level, "window_end": window["t_end"],
                            **{key: window[key] for key, *_ in QOIS}})
        # Largest change of each QoI over the windows slid back by up to
        # three periods from the analysis window
        recent = sensitivity["sliding"][-4:]
        for key, *_ in QOIS:
            values = [window[key] for window in recent]
            row[f"{key}_window_range"] = (max(values) - min(values)) / abs(row[key])

        recorded = gmsh["recorded"].get(coupling, {}).get(str(level))
        if recorded is None:
            notes.append(f"{name}: no recorded values for this coupling and level")
        elif not mesh["recorded_mesh"]:
            notes.append(f"{name}: recorded-value check SKIPPED (the mesh "
                         "differs from the recorded one)")
        else:
            limit = gmsh["recordedTolerance"]
            for key, unit, scale, _ in QOIS:
                difference = base.relative_error(row[key], recorded[key])
                row[f"{key}_recorded"] = recorded[key]
                row[f"{key}_recorded_difference"] = difference
                if difference > limit:
                    failures.append(
                        f"{name}: {key} = {format_qoi(row[key], scale)} {unit} differs "
                        f"from the recorded {format_qoi(recorded[key], scale)} {unit} "
                        f"by {100 * difference:.3f}% (tolerance {100 * limit:g}%)")
        rows.append(row)

    base.OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    csv_name = f"gmsh_{coupling}_levels.csv"
    if args.prepare_only:
        print("Prepared; run the cases, e.g. in a batch job, with the same "
              "command and --reuse instead of --prepare-only")
        return True
    if args.quick:
        base.write_csv(base.OUTPUT_ROOT / csv_name, rows)
        for row in rows:
            print(f"{row['case']}: {row['coupled_steps']} coupled steps, mean "
                  f"{row['iterations_mean']:.2f} (maximum "
                  f"{row['iterations_max']:.0f}) "
                  f"{'Newton' if coupling == 'monolithic' else 'coupling'} "
                  "iterations per step")
        print(f"Quick run {'completed' if not failures else 'FAILED'} for Gmsh "
              f"levels {levels}; results: {base.OUTPUT_ROOT / csv_name}")
        for message in failures:
            print(f"  - {message}")
        return not failures

    # Featflow level 4 on the finest level, with the tolerances of the
    # reference file
    finest = rows[-1]
    for key, unit, scale, reference_key in QOIS:
        reference = spec["references"][reference_key]
        error = base.relative_error(finest[key], reference["value"])
        finest[f"{key}_featflow_error"] = error
        if error > reference["tolerance"]:
            failures.append(
                f"{finest['case']}: {key} differs from Featflow level 4 by "
                f"{100 * error:.2f}% (tolerance {100 * reference['tolerance']:g}%)")

    passed = not failures
    for row in rows:
        row["pass"] = passed
    base.write_csv(base.OUTPUT_ROOT / csv_name, rows)
    base.write_csv(base.OUTPUT_ROOT / f"gmsh_{coupling}_window_sensitivity.csv",
                   sliding)

    header = ["| QoI | " + " | ".join(f"L{row['level']}" for row in rows)
              + " | Featflow L4 | Failer & Richter |",
              "|---|" + "---:|" * (len(rows) + 2)]
    for key, unit, scale, reference_key in QOIS:
        cells = [format_qoi(row[key], scale) for row in rows]
        cells.append(format_qoi(spec["references"][reference_key]["value"], scale))
        failer = gmsh["failerRichter2020"].get(key)
        cells.append("-" if failer is None else format_qoi(failer, scale))
        header.append(f"| {key} ({unit}) | " + " | ".join(cells) + " |")
    table = "\n".join(header)
    if [row["level"] for row in rows] == [1, 2, 3]:
        table += ("\n\n| QoI | L1 to L2 | L2 to L3 | Observed order | "
                  "Provisional GCI |\n|---|---:|---:|---:|---:|")
        cells_count = [row["fluid_cells"] for row in rows]
        for key, *_ in QOIS:
            order = analysis.observed_order([row[key] for row in rows], cells_count)
            text = ("-" if math.isnan(order["order"]) else f"{order['order']:.2f}",
                    "-" if math.isnan(order["gci"]) else f"{100 * order['gci']:.3f}%")
            table += (f"\n| {key} | {100 * order['change_12']:+.3f}% | "
                      f"{100 * order['change_23']:+.3f}% | {text[0]} | {text[1]} |")
    for row in rows:
        notes.append(
            f"{row['case']}: {row['fluid_cells']} fluid cells, dt = "
            f"{row['delta_t']:g} s, {row['cores']} rank(s), window "
            f"{row['window_start']:.4f}-{row['window_end']:.4f} s, mean "
            f"{row['iter_mean']:.2f} (maximum {row['iter_max']}) "
            f"{'Newton' if coupling == 'monolithic' else 'coupling'} "
            f"iterations per step, largest window-sensitivity change "
            f"{100 * max(row[f'{key}_window_range'] for key, *_ in QOIS):.3f}%"
        )
    notes += failures
    title = f"FSI3 Gmsh family, {coupling}"
    base.write_summary(title, passed, notes, table, csv_name)
    print(f"{title}: {'PASS' if passed else 'FAIL'}; results: "
          f"{base.OUTPUT_ROOT / csv_name}")
    for message in failures:
        print(f"  - {message}")
    return passed
