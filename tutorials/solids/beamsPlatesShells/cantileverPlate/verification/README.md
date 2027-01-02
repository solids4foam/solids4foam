# cantileverPlate verification study

This opt-in study adds the mesh-convergence sweep that the tutorial README
describes. The plate is clamped on one edge and free on the other three, and
there is no closed-form Kirchhoff solution for it, so the reference is a
converged Kirchhoff plate finite element solution of the same problem (12-DOF
ACM rectangular element, Richardson-extrapolated from 64 x 64 and 128 x 128
elements), recorded in `reference/cantileverPlate_verification_references.json`.
The study refines the mesh, reads the deflection along the free tip edge from
the written finite area field `w`, measures the error against that reference
and checks the observed order of accuracy. It also reports the order and the
extrapolated limit obtained from the computed values alone, by Richardson
extrapolation of the three finest meshes, which does not depend on the
reference.

It is deliberately separate from `regressionTest.sh`: the regression test
checks that the tutorial remains numerically stable, whereas this study
measures convergence. Nothing here is run by `tutorials/Alltest` or
`tutorials/Alltest-regression`.

## Running

Source an OpenFOAM.com environment (v2412 or newer) with solids4foam built,
and run:

```bash
cd tutorials/solids/beamsPlatesShells/cantileverPlate/verification
./Allverify
```

Useful options:

```bash
./Allverify --quick          # two coarsest levels, smoke test only
./Allverify --levels 1,2,3   # skip the finest level
./Allverify --reuse          # resume a sweep without re-running cases
./Allverify --coupled        # block-coupled solver, results under work/coupled
./Allverify --extrapolated   # coupled, free edge condition of the segregated
                             # solver, results under work/extrapolated
```

Each level is a complete copy of the tutorial under the ignored
`verification/work/` directory, so the tutorial itself and its regression test
are never modified. Results are written to the ignored
`verification/postProcessing/` directory as `mesh_convergence.csv`,
`verification_summary.md`, the error norms under `profiles/`, and, when
`gnuplot` is available, `cantileverPlate_convergence.pdf`.

## Mesh levels

Each level scales the two in-plane divisions of the single block by a power of
two and leaves the one through-thickness cell alone. The tutorial ships
level 2. The loop gain of the explicitly coupled `clampedMoment` condition
grows with refinement, so the study sets its `relaxationFactor` per level from
the reference file:

| Level | Cells | `clampedMoment` relaxation |
|---:|:---:|---:|
| 1 | 25 x 25 | 0.01 |
| 2 | 50 x 50 | 0.01 |
| 3 | 100 x 100 | 0.002 |
| 4 | 200 x 200 | 0.001 |

The whole default sweep takes about an hour in serial on an Apple M4 Pro:
levels 1 to 3 take about eight minutes together and level 4 about 55 minutes,
since the number of correctors grows as the `clampedMoment` relaxation factor
is reduced. With `--coupled` the whole sweep takes under a minute.

## Metrics

- `tip_midpoint`: the deflection at the midpoint of the free `right` edge,
  taken from the boundary values of `w` on the edges nearest the middle of the
  patch (the two central edges for an even number of cells). Reference
  0.0704747 m.
- `tip_mean`: the mean of the boundary values of `w` along the free `right`
  edge. Reference 0.0701213 m (the trapezoidal mean of the finite element
  nodal values).

The patch edge values are read in the order of the polyMesh patch faces, which
is the order the finite area mesh builds its patch edges in; the script checks
that each edge value is close to the value of its adjacent cell before using
them.

## Finite element reference

The reference values are those of the ACM element on 64 x 64 and 128 x 128
elements, extrapolated with the second order that the element has for the
deflection, $$w_\infty = w_{128} + (w_{128} - w_{64})/3$$:

| Elements | Tip midpoint (m) | Tip mean (m) |
|---:|---:|---:|
| 32 x 32 | 0.07047663 | 0.07012076 |
| 64 x 64 | 0.07047504 | 0.07012106 |
| 128 x 128 | 0.07047480 | 0.07012129 |
| extrapolated | 0.07047472 | 0.07012137 |

The convergence of the element is not uniform on this plate: the order
observed from three successive meshes is 2.5 to 2.7 for the tip midpoint, and
the tip mean is not monotonic. The extrapolation moves the 128 x 128 values
by 0.0001%, and a 256 x 256 solution, whose direct solve is already affected
by round-off, lies 0.0003% above the extrapolated values. The reference is
therefore taken to be uncertain to about 0.0005%, and differences from it
below about 0.001% are not significant.

## Acceptance criteria

The reference is a converged solution of the same equations, so the error
against it is the convergence measure:

- The relative error of `tip_midpoint` must decrease monotonically with
  refinement.
- Its net order must be at least 1.1 (the free edge conditions are imposed
  from one-sided estimates, so the observed order falls towards one on fine
  meshes).
- The finest mesh must be within 0.05%.

A `--quick` run only exercises the two coarsest meshes, which are not expected
to meet the accuracy tolerance, so it checks only that the sweep produces
usable numbers.

`verification/Allclean` removes the generated `work/` and `postProcessing/`
directories, as does `./Allclean all` in the case directory; the plain case
`./Allclean` keeps them.

## Reference results

Recorded with OpenFOAM v2606 on an Apple M4 Pro:

Deflection at the tip midpoint $$w_m$$ (reference 0.0704747 m) and the mean
tip deflection $$w_a$$ (reference 0.0701213 m), with their relative errors.

| Level | Cells | Corr. | w_m (m) | Error | w_a (m) | Error |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 625 | 8097 | 0.0707344 | +0.37% | 0.0703865 | +0.38% |
| 2 | 2500 | 10444 | 0.0705663 | +0.13% | 0.0702172 | +0.14% |
| 3 | 10000 | 27349 | 0.0705109 | +0.05% | 0.0701598 | +0.06% |
| 4 | 40000 | 45583 | 0.0704903 | +0.02% | 0.0701381 | +0.02% |

The tip midpoint error falls by a factor of two to three with every
refinement (successive orders 1.50, 1.34, 1.22; net order 1.35), and the mean
tip deflection converges at the same rate. The clamped edge treatment is
second order and the one-sided free edge estimates first order, so the
observed order falls towards one as the free-edge error takes over.
Richardson extrapolation of the three finest meshes gives an observed order of
1.43 and an extrapolated tip deflection of 0.0704781 m, 0.005% above the
finite element reference, which confirms that the scheme converges to the
reference solution. The same values are obtained with `--extrapolated`, the
coupled solver with `strongFreeEdgeMoment no;`, in one or two solves per
level.

With `--coupled` the solver uses its default free edge condition, which
imposes the vanishing bending moment on the free edges through the edge
value of `M`:

| Level | Cells | w_m (m) | Error | w_a (m) | Error |
|---:|---:|---:|---:|---:|---:|
| 1 | 625 | 0.0705804 | +0.150% | 0.0702275 | +0.151% |
| 2 | 2500 | 0.0705104 | +0.051% | 0.0701573 | +0.051% |
| 3 | 10000 | 0.0704860 | +0.016% | 0.0701327 | +0.016% |
| 4 | 40000 | 0.0704780 | +0.005% | 0.0701247 | +0.005% |

The successive orders are 1.57, 1.66 and 1.76 (net order 1.66), and
Richardson extrapolation of the three finest meshes gives 0.0704742 m,
0.001% below the finite element reference, which is the size of the
uncertainty of that reference.

## References

A. Adini, R. W. Clough, Analysis of plate bending by the finite element
method, NSF Report G7337, 1960 (the ACM rectangular element of the reference
solution).
