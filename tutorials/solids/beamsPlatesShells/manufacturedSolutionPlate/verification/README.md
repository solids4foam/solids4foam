# manufacturedSolutionPlate verification study

This opt-in study adds the mesh-convergence sweep that the tutorial README
describes. The reference is the manufactured solution of
`scripts/manufactured_solution.py`. The tutorial sets the load with its own
implementation, the utility `setManufacturedPlateSolution`, and the study
stops if the exact fields that the utility writes differ from the Python ones
by more than $$10^{-6}$$ relative, so the two cannot drift apart. The study
refines
the mesh for each mesh type, reads the written finite area fields `w`, `M` and
`theta`, measures their errors against the exact solution and checks the
observed order of accuracy where the discretisation is expected to converge.

It is deliberately separate from `regressionTest.sh`: the regression test
checks that the tutorial remains numerically stable, whereas this study
measures convergence. Nothing here is run by `tutorials/Alltest` or
`tutorials/Alltest-regression`.

## Running

Source an OpenFOAM.com environment (v2412 or newer) with solids4foam built,
and run:

```bash
cd tutorials/solids/beamsPlatesShells/manufacturedSolutionPlate/verification
./Allverify
```

Useful options:

```bash
./Allverify --quick                 # two coarsest levels, smoke test only
./Allverify --variants hex,skewHex  # skip the triangles (no gmsh needed)
./Allverify --levels 1,2,3          # skip the finest level
./Allverify --reuse                 # resume a sweep without re-running cases
./Allverify --coupled               # block-coupled solver, results under work/coupled
./Allverify --extrapolated          # coupled, free edge condition of the segregated
                                    # solver, results under work/extrapolated
```

Each level is a complete copy of the tutorial under the ignored
`verification/work/` directory, so the tutorial itself and its regression test
are never modified. Results are written to the ignored
`verification/postProcessing/` directory as `mesh_convergence.csv`,
`verification_summary.md`, the error norms under `profiles/`, and, when
`gnuplot` is available, one plot per variant,
`manufacturedSolutionPlate_convergence_<variant>.pdf`.

The `tri` variant needs `gmsh`. The segregated sweep takes about an hour for
the quadrilateral variants and longer for the triangles, most of it on the two
finest levels; the `--coupled` sweep takes a few seconds per variant.

## Mesh levels and variants

Level $$n$$ uses $$25 \cdot 2^{n-1}$$ cells per side for the quadrilateral
meshes and the same target spacing for the triangles; the tutorial ships
level 2. The three variants are the mesh types of the tutorial `Allrun`:

| Variant | Mesh | Orders checked |
|:---|:---|:---:|
| `hex` | uniform quadrilaterals from `blockMesh` | yes |
| `skewHex` | smooth fixed skew, up to 35 degrees non-orthogonal | `--coupled` |
| `tri` | unstructured triangles from Gmsh | `--coupled` |

The loop gain of the explicitly coupled `clampedMoment` condition grows with
refinement, so the study sets its `relaxationFactor` per level from the
reference file (0.01, 0.01, 0.002 and 0.001 for levels 1 to 4); the coupled
solver does not use it.

## Metrics

All errors are relative. The $$L_2$$ norms are area weighted over the cells
and normalised by the norm of the exact field; the $$L_\infty$$ norms are
normalised by the largest exact value:

- `w_l2_error`, `w_linf_error`: deflection at the cell centres;
- `M_l2_error`, `M_linf_error`: moment sum at the cell centres;
- `theta_l2_error`: rotation $$\theta = -\nabla w$$, the least-squares
  gradient of the computed deflection;
- `free_edge_w_linf_error`, `free_edge_M_linf_error`: boundary values on the
  free edge;
- `clamped_edge_M_linf_error`: boundary values of `M` on the clamped edge.

The finite area boundary values are compared with the exact solution at the
foot of the normal from the adjacent cell centre, which is where OpenFOAM.com
places them (`faPatch::delta()` is the normal projection of the vector from
the cell centre to the edge centre). The patch edge values are read in the
order of the polyMesh patch faces, which is the order the finite area mesh
builds its patch edges in; the script checks that each edge value is close to
the value of its adjacent cell before using them.

## Acceptance criteria

The $$L_2$$ error of `w` must decrease monotonically with refinement, and the
reference file sets, for each free edge condition and variant, the largest
error on the finest level and the lowest net orders:

| Condition | Variant | Finest $$L_2$$ `w` | Net order `w` | Net order `M` |
|:---|:---|---:|---:|---:|
| extrapolated | `hex` | 0.3% | 0.95 | 0.8 |
| strong | `hex` | 0.01% | 1.8 | 1.8 |
| strong | `skewHex` | 0.04% | 1.5 | 1.1 |
| strong | `tri` | 0.25% | 0.8 | 0.6 |

The extrapolated edge displacement is the free edge condition of the
segregated solver and of the `--extrapolated` runs; the strong condition is
that of the `--coupled` runs. The extrapolated edge displacement uses
one-sided estimates, so first order is the expected behaviour on the `hex`
mesh. It is not expected to converge on the `skewHex` and `tri` meshes: those
variants have no criteria with it, must only complete with finite errors, and
the summary says that they were not checked. Their results are reported so
that the behaviour on skewed meshes is visible.

Quick runs (`--quick`) check completion and finite errors only.

## Reference results

Recorded with OpenFOAM.com v2606 on an Apple M4 Pro with the coupled
solver. Two treatments of the free edge are compared: the extrapolated edge
displacement of the segregated solver (`--extrapolated`) and the strong free
edge moment condition, the default of the coupled solver (`--coupled`). The
tables give the relative $$L_2$$ errors of `w` and `M`; the other norms are in
the summary files.

The `clampedMoment` and the `freeEdgeDisplacement` conditions correct
the normal slope of a boundary cell whose centre is offset along the edge from
the edge centre. The correction is a second gradient of `w`, which the coupled
solver adds as a deferred correction with the same factorisation: on the
`skewHex` and `tri` meshes it takes 8 to 12 solves with the extrapolated edge
displacement and 4 to 6 with the strong condition, which keeps the correction
on the clamped edge only, and one on the `hex` mesh, where the offset
vanishes. The finest `hex` level takes a second solve, as the residual of the
direct solve is above the tolerance after the first. The segregated solver
gives the values of the extrapolated edge displacement to better than
$$10^{-4}$$ relative (checked on the two coarsest levels of every variant).

### hex

| Level | Cells | Extrap. w | Extrap. M | Strong w | Strong M |
|---:|---:|---:|---:|---:|---:|
| 1 | 625 | 1.22% | 1.07% | 0.331% | 0.292% |
| 2 | 2500 | 0.57% | 0.59% | 0.083% | 0.073% |
| 3 | 10000 | 0.28% | 0.31% | 0.021% | 0.018% |
| 4 | 40000 | 0.14% | 0.16% | 0.005% | 0.005% |

Net orders: 1.06 and 0.91 with the extrapolated edge displacement, 2.00 and
2.00 with the strong condition.

### skewHex

| Level | Cells | Extrap. w | Extrap. M | Strong w | Strong M |
|---:|---:|---:|---:|---:|---:|
| 1 | 625 | 10.4% | 4.81% | 0.702% | 0.533% |
| 2 | 2500 | 11.8% | 5.20% | 0.192% | 0.191% |
| 3 | 10000 | 12.3% | 5.37% | 0.056% | 0.080% |
| 4 | 40000 | 12.6% | 5.44% | 0.019% | 0.037% |

The extrapolated edge displacement does not converge. The strong condition
converges at orders 1.75 and 1.28.

### tri

| Level | Cells | Extrap. w | Extrap. M | Strong w | Strong M |
|---:|---:|---:|---:|---:|---:|
| 1 | 1472 | 41.8% | 51.0% | 0.805% | 1.87% |
| 2 | 5828 | 44.3% | 51.8% | 0.387% | 1.06% |
| 3 | 23266 | 45.0% | 52.1% | 0.213% | 0.48% |
| 4 | 92578 | 38.9% | 48.2% | 0.114% | 0.34% |

The extrapolated edge displacement does not converge. The strong condition
converges at about first order (0.94 and 0.83). The largest error of `M`
stays at several percent in single cells on the clamped edge, where the edge
moment is taken from the least-squares gradient.

## What limits the accuracy on skewed meshes

The error of the extrapolated edge displacement on the skewed and triangular
meshes was traced by replacing each edge condition in turn by the exact
boundary values
(evaluated at the foot of the normal) and by distorting only parts of the
mesh:

- With exact values on all edges, the interior discretisation on a smoothly
  skewed mesh gives the same 0.17% error as the uniform mesh.
- The clamped condition, the symmetry condition and the `freeEdgeMoment`
  condition keep their accuracy on skewed boundary cells.
- The `freeEdgeDisplacement` condition does not: distorting only the row of
  cells along the free edge reproduces the whole error, and the error grows in
  proportion to the tangential offset between the cell centres and their edge
  centres while it does not change with the mesh spacing.

The error is a smooth deflection mode, uniform along the free edge and shaped
like a cantilever under a tip shear force. The displacement condition
extrapolates the edge value of `w` from the cell gradient, which imposes the
vanishing bending moment only through a term of the order of the mesh spacing,
so the discrete system is weakly constrained against this mode. On a uniform
mesh the truncation errors of the condition are symmetric and do not excite it;
on a skewed boundary they do. The correction of the slope for the offset
removes about two thirds of the error on the `skewHex` mesh (it is 35% without
it) but not the weak constraint, so the error still does not decrease with
refinement.

The strong condition removes this weakness by imposing the vanishing bending
moment directly on the edge value of `M`, from the second difference of the
edge displacements along the edge. That alone leaves a first-order error
proportional to the offset on a skewed mesh (3.8% to 0.43% on the `skewHex`
levels): the finite area discretisation evaluates the normal slope on a
boundary edge at the foot of the normal from the cell centre, while the flux
belongs to the edge centre, and sets the boundary non-orthogonal correction to
zero. The strong condition therefore also adds the change of the slope over
that offset to the fluxes through the free edges, which gives the results
above. On the triangular mesh this correction does not help: the error of `w`
is 0.083% instead of 0.114% on the finest level without it.

The strong condition exists in the block-coupled solver only, so the
segregated solver keeps the extrapolated edge displacement; the model warns
when the cell centres at a free edge are offset along the edge by more than
5% of their distance to it. A
randomly perturbed mesh was also tried: with all edges clamped it is second
order, with a free edge the error stays bounded at a few tenths of a percent
but shows no clear order, since every level has a different random mesh.
