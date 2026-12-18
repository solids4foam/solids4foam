# radialTorsionalRing verification

This opt-in study runs the tutorial on up to three meshes (M1, M2, M3) and
three drives (torsion, radial, combined) and compares the results with the
semi-analytical reference. Nothing here is run by `tutorials/Alltest` or
`tutorials/Alltest-regression`. It needs `python3` with numpy and scipy.

```bash
./Allverify                         # M1, all three drives
./Allverify torsion M1 M2 M3        # torsion mesh study
./Allverify combined M3 np=8        # M3 runs in parallel (default 4 ranks)
./Allverify analyse                 # analyse the existing cases in work/
./Allclean                          # remove work/
```

Each case is a copy of the tutorial in `work/<drive>_<mesh>`. Its dictionaries
and reference are written by `scripts/makeCase.py`, it is run with the
tutorial `Allrun`, and `scripts/analyse_case.py` then writes `analysis.json`
and `series.csv`.
`scripts/convergence.py` then writes the errors, observed and self-convergence
orders and the mixed terms (combined minus torsion) for all cases in `work/`
to `work/convergence.{txt,json,csv}`.

## Scripts

- `scripts/rt_reference.py`: the reduced finite-amplitude model and its solver.
- `scripts/make_reference.py`: writes `reference.json` at every solver time
  step (about 2 s).
- `scripts/makeCase.py`: writes every dictionary of the case for a mesh, drive
  and rank count. The stored tutorial dictionaries are its M1 combined output:

  ```bash
  python3 scripts/makeCase.py /tmp/chk --mesh M1 --config combined \
      --no-reference
  ```

  then `diff -r` the `0`, `constant` and `system` directories against the
  tutorial; only the last digits of the two drive tables may differ between
  numpy versions.
- `scripts/analyse_case.py`: quantities of interest, errors against the
  reference, and the angular-momentum and energy balances of one case.
- `scripts/convergence.py`: the mesh-convergence and mixed-term analysis.
- `scripts/plotConvergence.py`: plots the errors of `work/convergence.json`
  against the mesh spacing (needs matplotlib):

  ```bash
  python3 scripts/plotConvergence.py work work/convergence.png
  ```

A run that stops before its end time is analysed over the time levels it
reached, with `"complete": false` in `analysis.json` and the balance windows
it does not reach reported as not covered; `convergence.py` reports a window as
incomplete if any of its cases stops before the window ends.

The interface of the mesh is a polygon of $$n_\theta$$ faces with vertices on
the circle $$R = B$$, so its face centres lie at
$$R_f = B\cos(\pi/n_\theta)$$. The solid diagnostics average the face-centre
displacement and rotation, and they are compared with the reference
displacement and rotation at $$R_f$$; the fluid wall velocities are divided by
$$\cos(\pi/n_\theta)$$ before comparison with the reference at $$b$$. The
difference between the reference at $$R_f$$ and at $$B$$ is a second-order
geometric correction, $$O(n_\theta^{-2})$$.

Errors are $$E = \max_t |q - q_{ref}| / \max_t |q_{ref}|$$ over
$$t > 2\Delta t$$, and observed orders $$\log_2(E_1/E_2)$$ are reported only
when the errors decrease monotonically.

## Checks of the reference

`referenceChecks/` holds the scripts, logs and findings of the checks of
`rt_reference.py` itself: integrator error against round-off (including
extended-precision runs) and the rigid-ring Stokes-layer limit. They were
made by the same author and AI-assisted tooling as the reference; see its
README.

The full analysis of the mesh study of December 2026 (time-step and coupling
checks, order sensitivity) is on the branch of the closed draft
philipcardiff/paper-fsi-verification#25, which is kept.
