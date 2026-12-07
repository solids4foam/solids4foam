#!/usr/bin/env bash
set -euo pipefail
IFS=$'\n\t'

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REGRESSION_ROOT="${SCRIPT_DIR}/regressionTests"

# Source solids4Foam scripts
source "${SCRIPT_DIR}/../../../../applications/scripts/solids4FoamScripts.sh"

# ============================================================
# clampedSymmetryEdge regression test
#
# The parallel synchronisation of the constrained point displacements
# (solidModel::correctPointDisplacement). The case is run in serial and on two
# processors split at y = 0, so that the clamped point at the origin is shared
# by processor 0, which holds the clamp (left), and processor 1, which holds
# only the symmetry plane (leftSymmetry) there. Checks:
#   - every processor copy of a point has the same pointD;
#   - pointD is zero at every clamped point, in every copy: the clamp is not
#     overridden by the symmetry plane;
#   - the parallel pointD equals the serial one, to the solver tolerance.
# ============================================================

COPY_TOL=1e-12      # copies of a point, relative to the largest |pointD|
CLAMP_TOL=1e-14     # clamped points, relative to the largest |pointD|
SERIAL_TOL=1e-6     # parallel against serial, relative to the largest |pointD|

ALLRUN_LOGFILE="log.Allrun"

echo "============================================================"
echo "clampedSymmetryEdge regression test"
echo "============================================================"
echo

if ! command -v mpirun > /dev/null 2>&1; then
    echo "SKIP: the test needs mpirun"
    exit 0
fi

if ! command -v python3 > /dev/null 2>&1; then
    echo "SKIP: the test needs python3"
    exit 0
fi

run_case() {
    local mode="$1"
    local case_dir="${REGRESSION_ROOT}/${mode}"

    rm -rf "${case_dir}"
    mkdir -p "${case_dir}"
    for item in 0 constant system Allrun Allclean; do
        cp -a "${SCRIPT_DIR}/${item}" "${case_dir}/"
    done

    (
        cd "${case_dir}"
        ./Allrun "${mode}" > "${ALLRUN_LOGFILE}" 2>&1
    )
}

failures=0

for mode in serial parallel; do
    echo "Running ${mode}"
    if ! run_case "${mode}"; then
        echo "FAIL: the ${mode} run failed"
        echo "      (see ${REGRESSION_ROOT}/${mode}/${ALLRUN_LOGFILE})"
        failures=$((failures + 1))
    fi

    # A skip is only valid if the tutorial declared one in the Allrun log
    if solids4Foam::regressionCaseSkipped \
        "${REGRESSION_ROOT}/${mode}/${ALLRUN_LOGFILE}"
    then
        echo "Skipping regression checks because the tutorial skipped in this environment"
        exit 0
    fi
done

if (( failures == 0 )); then
    if ! python3 -I - "${REGRESSION_ROOT}" "${COPY_TOL}" "${CLAMP_TOL}" \
        "${SERIAL_TOL}" <<'PYEOF'
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])
copy_tol, clamp_tol, serial_tol = (float(v) for v in sys.argv[2:5])


def list_body(path):
    """The entries of the first list in an OpenFOAM file (after FoamFile)."""
    text = path.read_text()
    text = re.sub(r"//.*", "", text)
    if "FoamFile" in text:
        text = text[text.index("}", text.index("FoamFile")) + 1:]
    match = re.search(r"(\d+)\s*\(", text)
    if not match:
        raise RuntimeError(f"no list in {path}")
    count = int(match.group(1))
    start = match.end()
    return count, text[start:]


def vectors(path):
    count, body = list_body(path)
    values = re.findall(r"\(\s*([^\s()]+)\s+([^\s()]+)\s+([^\s()]+)\s*\)",
                        body)[:count]
    if len(values) != count:
        raise RuntimeError(f"read {len(values)} of {count} vectors in {path}")
    return [tuple(float(c) for c in v) for v in values]


def labels(path):
    count, body = list_body(path)
    values = [int(v) for v in re.findall(r"-?\d+", body)[:count]]
    if len(values) != count:
        raise RuntimeError(f"read {len(values)} of {count} labels in {path}")
    return values


def point_field(case):
    """pointD of the latest time; the internalField list follows the key"""
    times = [d for d in case.iterdir()
             if re.fullmatch(r"[0-9.eE+-]+", d.name) and float(d.name) > 0]
    latest = max(times, key=lambda d: float(d.name))
    text = (latest / "pointD").read_text()
    text = text[text.index("internalField"):]
    tmp = case / "pointD.internalField"
    tmp.write_text(text[text.index("List<vector>") + len("List<vector>"):])
    return vectors(tmp)


def mag(v):
    return sum(c*c for c in v) ** 0.5


failures = 0

serial = root / "serial"
points = vectors(serial / "constant/polyMesh/points")
d_serial = point_field(serial)
scale = max(mag(v) for v in d_serial)
clamped = [i for i, p in enumerate(points)
           if abs(p[0]) < 1e-12 and p[1] < 1e-12]
print(f"Largest |pointD| (serial): {scale:.6e} m; clamped points: "
      f"{len(clamped)}")

copies = {}
for proc in sorted((root / "parallel").glob("processor*")):
    addr = labels(proc / "constant/polyMesh/pointProcAddressing")
    d_proc = point_field(proc)
    for local, global_point in enumerate(addr):
        copies.setdefault(global_point, []).append(d_proc[local])

copy_diff = 0.0
shared = 0
for values in copies.values():
    if len(values) > 1:
        shared += 1
        for v in values[1:]:
            copy_diff = max(copy_diff,
                            mag(tuple(a - b for a, b in zip(v, values[0]))))
clamp_max = max(mag(v) for i in clamped for v in copies[i])
serial_diff = max(mag(tuple(a - b for a, b in zip(v, d_serial[i])))
                  for i, values in copies.items() for v in values)


def check(name, value, tolerance):
    global failures
    if value <= tolerance*scale:
        print(f"PASS: {name}: {value:.3e} m <= {tolerance:g} of the largest")
    else:
        print(f"FAIL: {name}: {value:.3e} m > {tolerance:g} of the largest")
        failures += 1


print(f"Points shared by the processors: {shared}")
check("largest difference between processor copies", copy_diff, copy_tol)
check("largest |pointD| at a clamped point", clamp_max, clamp_tol)
check("largest difference from the serial run", serial_diff, serial_tol)
sys.exit(1 if failures else 0)
PYEOF
    then
        failures=$((failures + 1))
    fi
fi

if (( failures == 0 )); then
    echo "============================================================"
    echo "Regression test PASSED"
    echo "============================================================"
    exit 0
else
    echo "============================================================"
    echo "Regression test FAILED"
    echo "============================================================"
    exit 1
fi
