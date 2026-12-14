---
sort: 5
---

# Manufactured solution for the Kirchhoff plate: `manufacturedSolutionPlate`

---

Prepared by Ivan Batistić

---

## Tutorial Aims

- Verify the finite area Kirchhoff-Love plate model, including its clamped,
  free and symmetry edge conditions, with the method of manufactured
  solutions, where the exact deflection, moment sum and rotation are known
  everywhere;
- Measure the order of accuracy of the deflection, the moment sum and the
  rotation in the $$L_2$$ and $$L_\infty$$ norms, and along the edges;
- Show how the discretisation behaves on a uniform quadrilateral mesh, on a
  smoothly skewed quadrilateral mesh and on an unstructured triangular
  mesh.

---

## Case Overview

The plate is the $$L \times W \times h = 10$$ m $$\times~10$$ m $$\times~0.1$$
m plate of the other plate tutorials, with Young's modulus $$E = 200$$ GPa and
Poisson's ratio $$\nu = 0.3$$. The `left` edge ($$x = 0$$) is clamped
(`fixedValue` for `w`, `clampedMoment` for `M`), the `right` edge ($$x = L$$)
is free (`freeEdgeDisplacement`, `freeEdgeMoment`) and the `top` and `bottom`
edges are symmetry lines (`zeroGradient` for both fields). The density is
zero, so the single time step gives the static solution.

The manufactured deflection is

$$
w = w_0 \left[ a \left(\frac{x}{L}\right)^2 + b \left(\frac{x}{L}\right)^3
+ \left(\frac{x}{L}\right)^4 \right] \cos\left(\frac{\pi y}{W}\right),
$$

with $$w_0 = 0.1039$$ m, $$a = 1.8657$$ and $$b = -2.3845$$. The quartic
vanishes with its slope at the clamped edge, and $$a$$ and $$b$$ are chosen
so that the bending moment $$M_n = -D (\partial^2 w/\partial n^2 + \nu\,
\partial^2 w/\partial s^2)$$ and the Kirchhoff shear force $$V_n$$ vanish on
the free edge; the cosine makes the normal derivatives of $$w$$ and $$M$$
vanish on the top and bottom edges. The largest deflection is $$0.05$$ m on
the free edge. The load that produces this deflection,

$$
p = D \nabla^4 w,
$$

is set in `0/finite-area/p` at the face centres of the finite area mesh by
the small utility `setManufacturedPlateSolution`, which `Allrun` compiles from
the `src` directory of the case. It also writes the exact deflection and
moment sum as the fields `wExact` and `MExact` for comparison in ParaView. The
utility takes the plate lengths from the mesh and the thickness and material
from the case dictionaries.

The plate has one straight free edge between two symmetry lines. The case
therefore does not test the corners of a free edge, with a clamped or with
another free edge, or the terms of a curved free edge: those are compared
with reference solutions in the `cantileverPlate`, `doublyClampedPlate` and
`annularPlate` tutorials.

Three meshes with the same nominal spacing are available:

- `hex`: a uniform $$50 \times 50$$ quadrilateral mesh from `blockMesh`
  (default);
- `skewHex`: the same mesh skewed by `smoothlyDistortMeshPoints` with the
  fixed smooth mapping of `system/smoothlyDistortMeshPointsDict`, which
  leaves the plate edges in place, so that all cells, including
  those along the edges, are non-orthogonal by up to about 35 degrees. The
  mapping does not depend on the mesh, so the refinement levels form a
  consistent family for measuring the order;
- `tri`: an unstructured triangular mesh from Gmsh with the same target
  spacing, extruded to one layer of prisms (`gmsh/tri-unstructured.geo`),
  shown in Figure 1.

![Figure 1: The unstructured triangular finite area
mesh](./images/manufacturedSolutionPlate-triMesh.png)

Figure 1: The unstructured triangular finite area mesh of the `tri` variant
(5828 cells); the clamped edge is on the left and the free edge on the right.

---

## Running the Case

The case is run with the included `Allrun` script, which takes the mesh type
as an
optional argument:

```bash
./Allrun            # uniform quadrilaterals (hex)
./Allrun skewHex    # smoothly skewed quadrilaterals
./Allrun tri        # unstructured triangles, requires gmsh
```

The script creates the mesh, creates the finite area mesh with `makeFaMesh`,
sets the manufactured load with `setManufacturedPlateSolution` and runs
`solids4Foam`. The case runs with OpenFOAM.com v2412 or newer and
takes about 10 s on the quadrilateral meshes and 90 s on the triangles with
the segregated algorithm.

Setting `coupled yes;` in `constant/solidProperties` assembles the `M` and
`w` equations with their edge conditions into one linear system that is
solved with PETSc (a direct solve with MUMPS by default). The non-orthogonal
correction of the Laplacians is part of the matrix, so one solve gives the
solution in a fraction of a second; on the `skewHex` and `tri` meshes the
clamped edge condition adds a deferred correction, which takes four to six
solves with the same factorisation. This requires solids4foam to be compiled
with PETSc. The coupled solver has its own free edge condition, which is
compared with that of the segregated solver in the verification study below.

---

## Expected Results

The errors are measured against the exact solution at the cell centres. With
the default settings, on the $$50 \times 50$$ `hex` mesh the relative $$L_2$$
error of the deflection is 0.57% and that of the moment sum 0.59%; the
largest deflection is $$0.04984$$ m at the cells next to the free edge, where
the exact value at those cell centres is $$0.04938$$ m. On the skewed and
triangular meshes the free edge condition of the segregated solver does not
converge, and the model warns about it; the coupled solver converges on them,
see the verification study below.

---

## Verification and Convergence Study

The opt-in [`verification/`](verification/) directory refines each mesh type
from 25 to 200 cells per side and reports the errors of `w`, `M` and the
rotation `theta` in the $$L_2$$ and $$L_\infty$$ norms, the errors of the
boundary values on the free and clamped edges, and the observed orders:

```bash
cd verification
./Allverify                 # segregated solver
./Allverify --coupled       # block-coupled solver, seconds per sweep
./Allverify --extrapolated  # coupled, free edge condition of the segregated
                            # solver
```

Two treatments of the free edge are compared. The segregated solver imposes
the vanishing bending moment through the extrapolated edge displacement
(`freeEdgeDisplacement`), which the coupled solver also uses with
`strongFreeEdgeMoment no;`. By default the coupled solver imposes it
through the edge value of the moment sum (the strong form),
$$M_b = -D (1 - \nu) (\partial^2 w_b / \partial s^2 + \kappa\,
\partial w / \partial n)$$, and adds to the fluxes through free edges the
correction for the offset between the edge centre and the foot of the normal
from the cell centre, where the finite area discretisation evaluates the
normal slope. Relative $$L_2$$ error of $$w$$ on the coarsest and finest
levels, and the net order:

| Mesh | Extrapolated | Strong |
|:---|:---:|:---:|
| `hex` | 1.22% to 0.14%, 1.06 | 0.33% to 0.005%, 2.00 |
| `skewHex` | 10% to 13%, none | 0.70% to 0.019%, 1.75 |
| `tri` | 42% to 39%, none | 0.80% to 0.11%, 0.94 |

The extrapolated edge displacement is first order on the uniform mesh and
does not converge on meshes whose boundary cells are skewed: it imposes the
vanishing bending moment only through a term of the order of the mesh
spacing, which leaves the discrete system weakly constrained against a
smooth bending mode that the skewness excites. The strong form is second
order on the uniform mesh, keeps most of the second order on the smoothly
skewed mesh and is first order on the triangular mesh. Figures 2 to 4 show
the errors of the strong form.

![Figure 2: Convergence of the relative L2 errors of w and M on the uniform
mesh](./images/manufacturedSolutionPlate-convergence-hex.png)

Figure 2: Relative $$L_2$$ errors of the deflection and the moment sum against
the mesh spacing on the uniform quadrilateral mesh.

![Figure 3: Convergence of the relative L2 errors of w and M on the skewed
mesh](./images/manufacturedSolutionPlate-convergence-skewHex.png)

Figure 3: The same errors on the smoothly skewed quadrilateral mesh.

![Figure 4: Convergence of the relative L2 errors of w and M on the
triangular mesh](./images/manufacturedSolutionPlate-convergence-tri.png)

Figure 4: The same errors on the unstructured triangular mesh.

---

## References

P. J. Roache, Code verification by the method of manufactured solutions,
Journal of Fluids Engineering 124 (2002) 4-10.

M. Torlak, A finite-volume method for coupled numerical analysis of
incompressible fluid flow and linear deformation of elastic structures, PhD
thesis, TU Hamburg-Harburg, 2006 (the rotation-free plate formulation).
