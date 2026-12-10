#!/usr/bin/env python3
"""Run the opt-in TurekHron2006 verification study in isolated case copies.

The study runs the Turek-Hron FSI3 benchmark on the Gmsh fluid mesh family,
levels 1-3, and compares the periodic response (mean, amplitude and frequency
of the point-A displacement and of the drag and lift on the cylinder and
plate) between the levels, with the recorded values and with the published
reference values. The study itself is in hron_turek_gmsh.py.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve()
VERIFICATION = SCRIPT.parents[1]
TUTORIAL = VERIFICATION.parent
REFERENCE_FILE = VERIFICATION / "reference" / "HronTurek_verification_references.json"
WORK_ROOT = VERIFICATION / "work"
OUTPUT_ROOT = VERIFICATION / "postProcessing"


def fail(message: str) -> None:
    raise RuntimeError(message)


def command_exists(name: str) -> bool:
    return shutil.which(name) is not None


def replace_entry(path: Path, key: str, value: str) -> None:
    text = path.read_text()
    pattern = rf"^(\s*{re.escape(key)}\s+)[^;]+;"
    text, count = re.subn(pattern, rf"\g<1>{value};", text, flags=re.MULTILINE)
    if count != 1:
        fail(f"Expected one '{key}' entry in {path}, found {count}")
    path.write_text(text)


def dictionary_scalar(path: Path, key: str) -> float:
    match = re.search(
        rf"^\s*{re.escape(key)}\s+([-+0-9.eE]+)\s*;",
        path.read_text(),
        flags=re.MULTILINE,
    )
    if not match:
        fail(f"Could not read '{key}' from {path}")
    return float(match.group(1))


def relative_error(value: float, reference: float) -> float:
    return abs(value - reference) / abs(reference) if reference else abs(value - reference)



def study_cores(requested: str, factor: int, spec: dict) -> int:
    """The requested rank count, or the spec's per-level value for auto.

    spec is any dictionary with a "cores" entry, e.g. the "gmsh" part of the
    reference file.
    """
    if requested != "auto":
        return int(requested)
    return int(spec["cores"].get(str(factor), spec["cores"]["default"]))



def write_summary(title: str, passed: bool, notes: list[str], table: str,
                  csv_name: str) -> None:
    summary = OUTPUT_ROOT / "verification_summary.md"
    with summary.open("a") as handle:
        handle.write(f"## {title}\n\n")
        handle.write(f"- Result: {'PASS' if passed else 'FAIL'}\n")
        for note in notes:
            handle.write(f"- {note}\n")
        handle.write(f"- Data: `{csv_name}`\n\n")
        handle.write(table + "\n\n")



def write_csv(path: Path, rows: list[dict]) -> None:
    columns: list[str] = []
    for row in rows:
        for key in row:
            if key not in columns:
                columns.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coupling", choices=("iqnils", "robin", "monolithic"),
                        default="iqnils",
                        help="Dirichlet-Neumann IQN-ILS (default), Robin-Neumann or "
                        "quasi-monolithic Newton coupling")
    parser.add_argument("--levels", help="comma-separated Gmsh levels, e.g. 1,2,3 "
                        "(default)")
    parser.add_argument("--cores", default="auto",
                        help="MPI ranks per case: positive integer or auto (default, "
                        "those of the recorded runs)")
    parser.add_argument("--end-time", type=float,
                        help="override the end time in seconds (default 6.2, or "
                        "2.05 with --quick)")
    parser.add_argument("--write-interval", type=int,
                        help="write fields every N time steps (default: every 0.25 s)")
    parser.add_argument("--reuse", action="store_true",
                        help="reuse the prepared cases under verification/work: run "
                        "them, continue them from their latest checkpoint, or "
                        "analyse them again once they are complete")
    parser.add_argument("--prepare-only", action="store_true",
                        help="generate the meshes and prepare and decompose the cases "
                        "without running them")
    parser.add_argument("--quick", action="store_true",
                        help="short run that checks only that the cases run and meet "
                        "the coupling criteria")
    args = parser.parse_args()
    if args.cores != "auto" and (not args.cores.isdecimal() or int(args.cores) < 1):
        parser.error("--cores must be a positive integer or auto")
    if args.write_interval is not None and args.write_interval < 1:
        parser.error("--write-interval must be a positive integer")
    for executable in ("blockMesh", "solids4Foam"):
        if not command_exists(executable):
            fail(f"Required executable '{executable}' is unavailable. "
                 "Source OpenFOAM and build solids4foam first.")
    if not (TUTORIAL / "Allrun").is_file():
        fail(f"Tutorial not found at {TUTORIAL}")
    spec = json.loads(REFERENCE_FILE.read_text())
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    # Each run appends its section, so that, for example, an IQN-ILS run
    # followed by a Robin-Neumann run keeps both; delete the file to start
    # afresh
    summary = OUTPUT_ROOT / "verification_summary.md"
    if not summary.exists():
        summary.write_text("# TurekHron2006 verification summary\n\n")
    import hron_turek_gmsh
    return 0 if hron_turek_gmsh.gmsh_study(args, spec) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (RuntimeError, subprocess.SubprocessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(2)
