# radialTorsionalRing: checks of the semi-analytical reference

These checks test how accurately `../scripts/rt_reference.py` evaluates the
reduced model (the reference of this tutorial). They do not test the model
itself.

- **Integrator error against round-off** (`c1/`). The stored reference is
  limited by its spatial resolution (20 solid modes): in the combined drive
  it differs from 64 modes by 3.15e-8 of the peak (the torsion drive was not
  compared at 64 modes). Its time-integration error is at most
  2.2e-11, and round-off is at most 1.2e-12 (6e-12 at 48-64 modes).
- **Rigid-ring Stokes-layer limit** (`c2/`). A closed form and an
  independently coded eigenmode time-domain solution agree to 1.4e-10. The
  reference differs from them by 3.3e-4 (shear, torque) and 1.9e-4 (fluid
  angular momentum) at E = 2e8 Pa, ten times more at 2e7 Pa. Driving the
  time-domain solution with the reference's own wall rotation reduces this to
  1.5e-8, so the difference is the compliance of the ring, not an error of
  the reference.

`FINDINGS_17DEC.md` has every table. These numbers support the "provisional
category A" classification of the reference in the tutorial README.

## Provenance

- These checks were made on 17 Dec 2026 with `rt_reference.py` of solids4foam
  commit `c54acb87c` (git blob `b2ce9789`, unchanged in this tutorial). See
  `SOURCES.txt` and `ENVIRONMENT.txt`.
- They replace a statement made on 4 Nov 2026, quoted in
  `ORIGINAL_4NOV_CLAIMS.md`. The scripts and outputs behind that statement
  were not preserved and have not been recovered. The checks here were made
  anew, and the corrected values are listed below.
- All of this comes from the same author and AI-assisted tooling as the
  reference, starting from the same reduced equations. It is not an
  independent implementation by another group, and the model-form limit of
  the rotationally invariant (n = 0) reduction is not examined.
- No CFD or FEM was run.

## Contents

- `c1/`: integrator and round-off.
  - `rtgen.py`: dtype-generic right-hand side. `test_rtgen.py` shows that it
    reproduces `rt_reference` to 4e-18.
  - `radau_fixed.py`: fixed-step 3-stage Radau IIA, order 5.
  - `run_fixed.py`, `run_radau.py`: drivers.
  - `compare*.py`: tables.
  - The logs of every run.
- `c2/`: Stokes layer.
  - `closed_form.py`, `refine_cf.py`: closed form and quadrature refinement.
  - `timedomain.py`, `compare_td.py`, `cf_vs_td_M.py`: the eigenmode
    time-domain solution.
  - `run_ref.py`: the reference at E = 2e7 and 2e8 Pa.
  - `residuals.py`: the reference against both.
  - `td_with_omegaB.py`: the attribution check.
  - The logs of every run.
- `SHA256SUMS`: every file here.

The raw histories (`*.npz`, about 60 MB) are not in this repository. They are
kept in the author's evidence archive, `ring-reference-recheck-2026-12-17.tar.gz`
(sha256 `105b92e3e2e7a41ea0648a4792cf2cf9f48e851143aeb2710e3f2ffc3c45b847`),
which also holds the 1 Nov 2026 originals. That archive is not public.

## Mixed-precision Newton

The extended-precision (x87 `np.longdouble`) runs work as follows:

- The collocation residual is evaluated in x87, with matrices built from
  40-digit mpmath values.
- The Newton corrections use a float64 LU and a float64 finite-difference
  Jacobian.
- The iteration runs to 4 eps.

It converges to the x87 solution of the collocation equations, but the linear
solves are not carried out in x87.

## Running

Python 3 with numpy, scipy and mpmath:

```bash
bash REPRODUCE.sh full    # everything, about 2 h on one core
bash REPRODUCE.sh quick   # analysis only; needs the .npz files of the archive
```

From this repository only `full` can be run: it computes the histories first.
Both modes write the regenerated tables to `*.rerun.log`, next to the stored
logs, which they do not overwrite. mpmath is needed for the 40-digit
collocation nodes, weights and Radau tableau of the extended-precision runs;
float64 cannot represent them to x87 accuracy. The extended-precision runs
need an x86_64 platform, where `np.longdouble` is x87 80-bit; `run_fixed.py`
stops elsewhere.

`SHA256SUMS` lists every file here, including this README. Regenerate it
after any edit: `sha256sum $(awk '{print $2}' SHA256SUMS) > SHA256SUMS.new`,
then replace the old file.

`REPRODUCE.sh` first copies `../scripts/rt_reference.py` here. The
adaptive-Radau numbers depend slightly on the scipy version (1.8.0 here).

## Corrections to the 4 Nov 2026 values

<!-- markdownlint-disable MD013 -->

| 4 Nov value | Measured here |
| :-- | :-- |
| stored reference within 1.7e-11 | 2.2e-11 for a regenerated reference |
| T_A "about 4e-10" | about 1.4e-11 |
| shear residual 3.1e-4 at E = 2e8 | 3.32e-4 |
| round-off at most 1e-12 | at most 1.15e-12 at 20 modes; 6e-12 at 48-64 modes |

<!-- markdownlint-enable MD013 -->

## Licence

`c1/rtgen.py` and `c2/closed_form.py` re-implement code of this tutorial and
carry GPL-3.0-or-later SPDX headers. The other files are distributed under
the solids4foam licence (GPL-3.0-or-later), like the rest of the tutorial.
