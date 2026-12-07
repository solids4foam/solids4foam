---
sort: 16
---

# Clamp Meeting a Symmetry Plane in Parallel: `clampedSymmetryEdge`

Prepared by Philip Cardiff

---

## Tutorial Aims

- Test the parallel synchronisation of the constrained point displacements
  (`pointD`) of the cell-centred solid models, where a processor boundary
  meets the edge of a constrained patch.

## Case Overview

A 2-D linear elastic block, 0.4 m by 0.2 m, is loaded by a downward traction
on its right end. Its left end is clamped below `y = 0` (patch `left`) and
lies on a symmetry plane above it (patch `leftSymmetry`). The point at the
origin, where the two patches meet, is clamped.

The case is decomposed onto two processors at `y = 0` (`simple`, `n (1 2 1)`):
processor 0 holds the clamp and processor 1 only the symmetry plane at the
origin. Each processor constrains the point displacement only on the patch
faces it holds, so without a synchronisation the copy of the point on
processor 1 keeps the symmetry value, a non-zero vertical displacement, and
the two copies differ. A mesh moved with this field would no longer match
across the processor boundary, which matters when a solid model moves a
fluid mesh, e.g. in the quasi-monolithic fluid-solid coupling.

`solidModel` synchronises the copies of every constrained point: a copy takes
the value of the copies with the strongest constraint, where a fixed value
overrides a symmetry plane, which overrides the interpolated value. This is
done on OpenFOAM.com and OpenFOAM.org; the case does not run with
foam-extend.

## Running the Case

```bash
./Allrun            # serial
./Allrun parallel   # two processors
```

## Regression Test

`./regressionTest.sh` runs the case in serial and on two processors and
checks that:

- every processor copy of a point has the same `pointD`;
- `pointD` is zero at every clamped point, in every copy;
- the parallel `pointD` equals the serial one, to the solver tolerance.

Without the synchronisation, the copies differ by 5.6e-7 m, 1.5% of the
largest displacement. With a synchronisation that took the copy of the
largest magnitude, the clamped point took the symmetry value.
