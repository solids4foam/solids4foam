<!-- markdownlint-disable MD013 MD034 -->

# The 4 November 2026 claims, verbatim

Source: public comment by SairamPV94 on philipcardiff/paper-fsi-verification PR #25, 2026-11-04T20:56:50Z,
https://github.com/philipcardiff/paper-fsi-verification/pull/25#issuecomment-6641912314 (item 1, quoted unchanged).
The scripts, outputs and reference files behind these statements were NOT preserved and have NOT been recovered;
this package contains an independent reconstruction made on 17 December 2026 (see README.md).

> 1. **Independent check of the 1e-11 plateau (partly addressed).** A fixed-step fifth-order integrator, run in float64 and in x87 extended precision with matrices built from 40-digit values, differs by at most 1e-12 of peak for 12 observables of the torsion, combined and radial members. The old plateau was adaptive-integrator error, not round-off. The stored reference is within 1.7e-11 of peak of the converged solution of the same discretisation; the drive torque T_A is only bounded to about 4e-10 (the finest-mesh comparison is not yet in its asymptotic time regime). The earlier unexplained 3.5e-3 H_f residual in the rigid-ring Stokes check is resolved: it was an under-resolved convolution quadrature in my check. With it converged, the closed form agrees with an independent time-domain solver to about 1e-11, and the residual is 1.9e-4 (H_f) and 3.1e-4 (shear) at E = 2e8 Pa, scaling with ring compliance. These checks use the same equations and code lineage, so they are not an independent implementation, which is still missing. Category A remains provisional.
