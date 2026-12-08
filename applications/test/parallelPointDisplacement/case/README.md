# Constrained point displacements in parallel

This case checks the parallel synchronisation of the constrained point
displacements (`pointD`) of the cell-centred solid models
(`solidModel::correctPointDisplacement`), where a processor boundary meets
the edge of a fixed-value or symmetry patch. No tutorial regression test
checks it.

## The case

A 2-D linear elastic block, 0.4 m by 0.2 m, is loaded by a downward traction
on its right end. Its left end has a prescribed displacement of
(1e-6 0 0) m below `y = 0` (patch `left`), normal to the symmetry plane above
it (patch `leftSymmetry`). At the origin, where the two patches meet, the
prescribed value is applied and its normal component is then set to zero by
the symmetry plane, so the point does not move.

The case is decomposed onto two processors at `y = 0` (`simple`, `n (1 2 1)`):
at the origin, processor 0 holds only the prescribed patch and processor 1
only the symmetry plane. Each processor constrains the point displacement
only on the patch faces it holds, so without a synchronisation the copy on
processor 0 keeps the prescribed value and the copy on processor 1 the
symmetry value, a non-zero vertical displacement: the copies differ, and a
mesh moved with this field would no longer match across the processor
boundary. This matters when a solid model moves a fluid mesh, e.g. in the
quasi-monolithic fluid-solid coupling.

`solidModel` synchronises the copies of every constrained point, so that each
copy takes the value of a serial run: the fixed value where any copy has one,
otherwise the value of a copy on a symmetry plane, with the components of
every symmetry plane through the point set to zero. This is done on
OpenFOAM.com and OpenFOAM.org; the case does not run with foam-extend.

## Running the case

```bash
./Allrun            # serial
./Allrun parallel   # two processors
```

## The checks

`./regressionTest.sh` runs the case in serial and on two processors and
checks that:

- every processor copy of a point has the same `pointD`;
- `pointD` equals the serial value at the prescribed points and the origin,
  in every copy, and the prescribed value below the origin; its normal
  component is zero on the symmetry plane, and it is zero at the origin, in
  serial and in every copy;
- the block deforms away from the left end;
- the parallel `pointD` equals the serial one, to the solver tolerance.

Without the synchronisation the processor copies at the origin differ.
Synchronisations that took the copy of the largest magnitude, or that let a
fixed value override a symmetry plane, gave the origin the prescribed value;
in serial it does not move.

`tutorials/Alltest-regression` runs it with the tutorial regression tests.
