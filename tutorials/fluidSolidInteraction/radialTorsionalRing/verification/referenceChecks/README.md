# Checks of the reference solution

These scripts check how accurately `../scripts/rt_reference.py` solves its
reduced equations. They run no CFD, and they do not test the reduction to
rotationally invariant motion itself.

## How to Run

From the `verification` directory, with Python 3, numpy, scipy and mpmath:

```bash
./Allverify reference        # about 5 minutes on one core
./Allverify reference full   # about an hour on one core
```

mpmath provides the 40-digit coefficients of the time integrator and of the
extended-precision matrices, which double precision cannot represent.

The full mode adds the rows marked "full" below. Its round-off check needs an
x86_64 platform, where `np.longdouble` is the x87 80-bit type, and is skipped
elsewhere. The scripts print the differences without a pass or fail verdict:
compare them with the tables below.

## What is Checked

- **Time integration** (`checkTimeIntegration.py`): the reference, which uses an
  adaptive Radau integrator, is compared with a separate implementation of the
  same equations (`rtgen.py`). That one uses a fixed-step fifth-order Radau IIA
  method (`radau_fixed.py`) with an eighth of the tutorial time step. A time
  step is accepted only if the error left in its equations is below
  5e4 times the machine precision, relative to the scale of each component;
  otherwise the run stops with an error.
- **Matrices**: the reference builds its spatial differentiation matrices in
  double precision. The fixed-step solution with these matrices is compared with
  the solution with matrices computed with 40 digits.
- **Round-off**: the same fixed-step calculation is repeated in x87 extended
  precision, with spectral matrices computed with 40 digits. The equations are
  evaluated in extended precision; the Newton corrections use a double-precision
  factorisation.
- **Spatial resolution**: the 20 solid modes of the reference are compared with
  64, and its 32 fluid nodes with 48.
- **Rigid-ring limit** (`checkStokesLayer.py`): for a stiff ring and a small
  rotation, the fluid swirl is a Stokes layer. It is solved in closed form
  (`closed_form.py`) and, separately, with eigenmodes in the time domain
  (`timedomain.py`). The reference is compared with both the rigid ring and the
  eigenmode solution driven by the wall rotation of the reference itself. This
  check runs the reference solver with 16 solid modes and a relative tolerance
  of 1e-10; the reference of the tutorial uses 20 modes and 1e-11.

## Results

The differences are the maximum over time, relative to the peak value. The first
table gives the worst of 12 quantities: rotation, displacement, flow rate,
pressure, tractions, torques and angular momenta.

<!-- markdownlint-disable MD013 -->

| Check | Mode | Torsion | Radial | Combined |
| :-- | :-- | :-: | :-: | :-: |
| Fixed step: a quarter against an eighth of the time step | quick | 1.7e-12 | 5.1e-13 | 1.3e-12 |
| Time integration: reference against fixed step | quick | 1.3e-11 | 6.7e-12 | 2.5e-11 |
| Matrices: double precision against 40 digits | quick | 1.1e-12 | 1.1e-12 | 1.1e-12 |
| Round-off: double against extended precision | full | 4.6e-13 | 9.9e-13 | 5.2e-13 |
| Spatial resolution: 48 against 64 solid modes | full | 9.4e-12 | 4.6e-12 | 7.2e-12 |
| Spatial resolution: 20 against 64 solid modes | full | 2.1e-8 | 3.4e-12 | 3.1e-8 |
| Spatial resolution: 32 against 48 fluid nodes | full | 8.4e-13 | 8.9e-13 | 1.1e-12 |

| Rigid-ring limit | Mode | Wall shear traction | Fluid angular momentum |
| :-- | :-- | :-: | :-: |
| Closed form against eigenmode solution | quick | 4.3e-11 | 5.5e-12 |
| $$E$$ = 2e7 Pa: reference against rigid ring | quick | 3.4e-3 | 2.0e-3 |
| $$E$$ = 2e7 Pa: reference against its own wall rotation | quick | 2.3e-9 | 2.6e-8 |
| $$E$$ = 2e8 Pa: reference against rigid ring | full | 3.3e-4 | 1.9e-4 |
| $$E$$ = 2e8 Pa: reference against its own wall rotation | full | 2.4e-8 | 3.2e-7 |

<!-- markdownlint-enable MD013 -->

The largest error left in the equations of a time step is 3.7e-14 in double
precision with 20 solid modes, 8.2e-13 with 48 and 3.7e-12 with 64, and 6.8e-18
in extended precision with 20. The limits are 1.1e-11 and 5.4e-15.

These values were computed on x86_64 with Python 3.9.6, numpy 2.0.2, scipy
1.13.1 and mpmath 1.4.1. Values near 1e-11 and below change somewhat with the
platform and the versions of numpy and scipy.

## Conclusions

- The number of solid modes sets the accuracy with which the reference solves
  the reduced equations: about 3e-8 of the peak. The effects of the time
  integration (below 3e-11), the fluid nodes, the double-precision matrices and
  round-off (about 1e-12 each) are much smaller, and adding them does not
  change this estimate.
- This is more than four orders of magnitude below the smallest solids4foam
  error in the tutorial `README.md` (8.2e-4).
- The difference between the reference and the rigid ring falls by a factor of
  ten when the ring is ten times stiffer, and almost disappears when the wall
  rotation of the reference is used. It is therefore caused mainly by the
  deformation of the ring. This check covers small rotations without fluid
  convection only.
- The checks were made by the author of the reference with the same AI-assisted
  tooling and start from the same reduced equations. They are not an independent
  implementation by another group.
