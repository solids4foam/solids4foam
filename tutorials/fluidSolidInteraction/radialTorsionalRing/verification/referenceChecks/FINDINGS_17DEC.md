<!-- markdownlint-disable MD013 -->

# Re-verification of the 4 Nov 2026 claims (C1, C2): radialTorsionalRing semi-analytical reference

Date: 2026-12-17. All numbers below were computed in this session. Nothing is copied from the 4 Nov comment
except where a row is labelled "claimed".

## Environment

- Python 3.10.12, numpy 1.21.5, scipy 1.8.0, mpmath 1.2.1 (system). This differs from the versions named in
  make_reference.py (numpy 1.26.4 / scipy 1.11.4, and numpy 2.5.5 / scipy 1.18.1). The adaptive Radau results can
  therefore differ in detail from the original runs (step-size sequences differ). The fixed-step results do not
  depend on scipy's integrator.
- 1 core per job, at most 2 jobs at once (OMP_NUM_THREADS=1). The node was shared, with load around 180.
- `np.longdouble` is x87 80-bit (eps 1.08e-19).
- Model code: `rt_reference.py` from src_c54acb87c (copied next to the scripts by `REPRODUCE.sh`). Apart from comments it is identical
  to the 1 Nov copy (diff with comment lines removed: only the docstring line "Discretisation (independent of the
  earlier ...)"). A copy of the 1 Nov version, rt_reference_1nov.py, is in the private evidence archive only.

---------------------------------------------------------------------------------------------------------------

## C2: rigid-ring Stokes check

Scripts (`c2/`):

- `closed_form.py` re-implements the closed form of stokes_rigid_ring_check.py, vectorised. Each quadrature is a
  parameter: Gauss points in u and number of composite panels, the fixed-Talbot M, and the radial Gauss points for
  H_f, or nr=0 for the exact antiderivative (int x^2 I1(kx) dx = x^2 I2(kx)/k, int x^2 K1 = -x^2 K2/k).
- `refine_cf.py` refines each quadrature separately. Log: refine_cf.log.
- `timedomain.py` and `compare_td.py` form the independent time-domain solver. It uses the lifting
  w = r*omega_A(t) + v; rigid rotation satisfies the PDE and both boundary conditions exactly. Space is Chebyshev
  collocation with N = 24, 32, 48, 64. Time is integrated exactly per eigenmode,
  `a_k(t) = beta_k * int_0^t exp(lam_k (t-s)) omega_A'(s) ds`, using scipy quad. It uses no Laplace transform, no
  Talbot and no Bessel functions. Logs: compare_td.log and cf_vs_td_M.log.
- `run_ref.py` computes the reference exactly as the 1 Nov script does (Ns=16, Nf=32, rtol 1e-10, 40 times in
  0.05-2 s, theta0=1e-3, convection off). It ran for E = 2e7 (70.5 s) and E = 2e8 (808 s on the loaded node; 349 s
  on 1 Nov).
- `residuals.py` compares the reference with the closed form and the time-domain solution.
- `td_with_omegaB.py` is an attribution check: the time-domain solver is driven by the reference's own interface
  rate omega_B(t) instead of the prescribed omega_A(t).

### Which quadrature was under-resolved (closed form, 40 times; max_t|X - best|/peak)

The best value uses 96 Gauss points x 8 panels in u, Talbot M=32 and the exact radial integral.

| variant                         | sigma_rt(B) | H_f      |
|---------------------------------|-------------|----------|
| orig: 48u, 1 panel, M32, nr60   | 6.46e-4     | 3.42e-3  |
| 48u, M32, exact r               | 6.46e-4     | 3.42e-3  |
| 48u, M32, nr120 / nr240         | 6.46e-4     | 3.42e-3  |
| 96u, 1 panel, M32, nr60         | 6.9e-6      | 3.6e-5   |
| 48u x 4 panels, M32, exact      | 1.5e-9      | 5.9e-9   |
| 96u x 4 panels, M32, exact      | 1.3e-11     | 2.4e-12  |
| 96u x 8, M24                    | 1.0e-10     | 4.4e-12  |
| 96u x 8, M48                    | 4.2e-8      | 1.7e-9   |
| 96u x 8, M64                    | 1.7e-5      | 5.8e-7   |
| 48u, M48 / M64, nr60            | 6.46e-4 / 6.35e-4 | 3.42e-3 |

- The u-quadrature of the convolution (48-point Gauss over [0, sqrt t]) is the under-resolved one. Neither the
  radial quadrature (60 points already agree with the exact integral to 1e-9 relative) nor Talbot M=32 is the
  problem.
- Raising Talbot M to 48 or 64 makes the result worse, because of float64 cancellation (exp(r tau) = exp(0.4 M)).
- Consistency check: this vectorised original-settings closed form reproduces the 1 Nov output to every printed
  digit. Peaks are 4.950895 (shear) and 1.317775 (H_f). The residuals of the reference against it at E=2e8 are
  5.867e-4 and 3.479e-3, identical to stokes_rigid_ring_check.output_E2e8.txt.

### Closed form against the independent time-domain solver (max_t|TD64 - CF|/peak)

| closed form (u: 96 x 8 panels)  | sigma_rt(B) | H_f     |
|---------------------------------|-------------|---------|
| M=16                            | 2.5e-10     | 8.9e-12 |
| M=20                            | 4.3e-11     | 6.0e-12 |
| M=24                            | 4.2e-11     | 6.1e-12 |
| M=28                            | 4.8e-11     | 6.1e-12 |
| M=32                            | 1.4e-10     | 3.4e-12 |
| M=40                            | 1.4e-9      | 7.9e-11 |

Time-domain self-convergence, N=48 against N=64: 2.1e-12 (shear) and 9.6e-12 (H_f). With 64 u-points x 16
panels the numbers are the same.

Agreement is about 4e-11 (shear) and 6e-12 (H_f) at the best Talbot M. At the original M=32 it is 1.4e-10 for the
shear.

### Residual of the reference against the converged closed form (CF: 96u x 8, M24, exact r; TD N=64 gives the same to 4 digits)

| E [Pa] | max abs(omega_B-omega_A)/max abs(omega_A) | sigma_rt(B) | T_B     | H_f     | old (48u) CF: shear / H_f |
|--------|---------------------|-------------|---------|---------|---------------------------|
| 2e8    | 2.611e-4            | 3.318e-4    | 3.318e-4| 1.942e-4| 5.867e-4 / 3.479e-3       |
| 2e7    | 2.618e-3            | 3.395e-3    | 3.395e-3| 1.951e-3| 3.395e-3 / 4.052e-3       |

The ratio between E=2e7 and E=2e8 is 10.2 (shear) and 10.0 (H_f). The residual is proportional to compliance 1/E
and tracks the wall slip omega_B - omega_A.

Attribution check at E=2e7: the TD solver driven by the reference's own omega_B(t), from dense output and the model
right-hand side, gives a reference-vs-TD residual of 1.2e-9 (shear and T_B) and 1.5e-8 (H_f). With the prescribed
omega_A(t) the residual is 3.4e-3 and 2.0e-3. The residual is therefore entirely the rigid-ring idealisation, and
the reference's fluid part agrees with the independent solver to about 1e-9..1e-8. That level is limited by the
dense-output and quad accuracy of this check, not established as a bound on the reference.

### Verdict C2: REPRODUCED (with one small numerical deviation)

| item                                         | claimed           | measured                          |
|----------------------------------------------|-------------------|-----------------------------------|
| cause of the 3.5e-3 H_f residual            | under-resolved convolution quadrature | yes: the 48-pt Gauss in u (not Talbot, not radial) |
| closed form vs independent TD solver        | about 1e-11       | 4e-11 shear, 6e-12 H_f (best M); 1.4e-10 shear at M=32 |
| residual H_f at E=2e8                       | 1.9e-4            | 1.94e-4                           |
| residual shear at E=2e8                     | 3.1e-4            | 3.32e-4                           |
| scales with ring compliance                 | yes               | yes: 2e7/2e8 ratio 10.2 (shear), 10.0 (H_f); collapses to 1e-9 when driven with omega_B |

The measured shear residual is 3.32e-4, not 3.1e-4, a 7% difference. A likely cause is that the 4 Nov run used a
different time grid or reference integration (scipy version). The 2e8 reference here was integrated with scipy
1.8.0. This was not verified.

---------------------------------------------------------------------------------------------------------------

## C1: integrator error against round-off in the reference refinement plateau

Scripts (`c1/`):

- `rtgen.py` is a dtype-generic re-implementation of Model.rhs and of the 12 observables for the benchmark members
  (neo-Hookean, fluid with convection, C-inf ramp). Every constant is formed in the working dtype. With mp=1 the
  GLL and Chebyshev nodes, weights, differentiation matrices and Clenshaw-Curtis weights, and the parameters
  (nu_s=0.3, 2/3, G, lambda, kappa), are computed with mpmath at 40 digits and rounded once to the dtype (hi+lo
  for longdouble). With mp=0 the float64 matrices are built exactly as rt_reference builds them.
  - Validation (test_rtgen.py): the float64, mp=0 version reproduces rt.Model.rhs to 4e-18 relative and the
    observables bit-for-bit or to 2e-16.
  - Remark: rt_reference's numpy-built GLL differentiation matrix differs from the 40-digit one by 2.0e-13
    relative. The Chebyshev matrix differs by 1.4e-14.
- `radau_fixed.py` is a fixed-step 3-stage Radau IIA (order 5, L-stable) with a 40-digit tableau. The stage
  equations are solved by simplified Newton with mixed-precision iterative refinement:
  - The residual of the collocation equations is evaluated entirely in the working dtype (x87 for the
    extended-precision runs).
  - The correction uses a float64 LU of I - h(A x J) with a float64 finite-difference Jacobian.
  - It iterates until the scaled correction is below 4 eps or stagnates.
  - It therefore converges to the solution of the collocation equations in the working precision. No own
    longdouble LU was needed.
  - Step sizes are h = dt/k with dt = 0.0025 and k = 1, 2, 4, 8, integrated over [0, 2.005] (the make_reference
    grid).
- `run_radau.py` calls rt.solve exactly as make_reference.write_reference does (Ns=20, Nf=32, Radau, t_eval =
  k*0.0025, k=0..802), with rtol in {1e-11, 1e-12, 1e-13}. Two atol settings are used:
  - "orig": rt.solve default, atol = 1e-12 x amplitude scale, independent of rtol.
  - "tight": atol_scale = 0.1 rtol.
- `compare.py` and `compare_ns.py` produce the tables. Logs: compare_main.log, compare_ns.log, batch1.log,
  batch2.log.

Metric: max over the 803 grid times of |difference| / max over time |q|, for alpha_B, omega_B, T_B, sig_rt_b, T_A,
H_f, H_s, u_B, Q, p_b, sig_rr_b and sig_nv_b. The radial member has no rotation, so its 7 rotational observables
are identically 0 and are skipped, leaving 5.

Run times (1 core):

- Radau rtol 1e-11 at Ns=20: 1.7-5.6 s.
- Fixed step h=dt/8 at Ns=20: 20-25 s in float64 and 28-30 s in x87.
- See the Ns=48/64 section for the larger runs.

### (c) Round-off: same fixed-step method and same 40-digit matrices, float64 against x87 (max over observables)

| h      | torsion  | combined | radial   | worst observable |
|--------|----------|----------|----------|------------------|
| dt/2   | 6.0e-13  | 3.4e-13  | 3.1e-13  | p_b / sig_rr_b   |
| dt/4   | 5.0e-13  | 3.9e-13  | 4.1e-13  | p_b / sig_rr_b   |
| dt/8   | 1.15e-12 | 5.4e-13  | 1.11e-12 | p_b / sig_rr_b   |

At h=dt/8, the observables other than p_b and sig_rr_b are below 5.7e-13 (T_B and sig_rt_b about 5e-13, T_A
about 2e-13). The others are 1e-13 or less.

Matrix construction effect, float64 with numpy-built matrices against float64 with 40-digit matrices (h=dt/8):
1.2e-12 (torsion), 6.7e-13 (combined) and 1.4e-12 (radial), worst again in p_b and sig_rr_b. This is a
perturbation of the discretisation, not round-off in the time stepping.

### (b) Fixed-step truncation error (x87, 40-digit matrices; float64 with numpy matrices in brackets)

| comparison         | torsion             | combined            | radial              |
|--------------------|---------------------|---------------------|---------------------|
| h=dt/2 vs dt/8     | 2.9e-11             | 7.9e-12             | 7.1e-13             |
| h=dt/4 vs dt/8     | 8.7e-13 [1.6e-12]   | 5.3e-13 [1.0e-12]   | 2.2e-14 [9.1e-13]   |
| h=dt vs dt/8 (f64) | [9.2e-10]           | [2.8e-10]           | [2.3e-11]           |

The ratio between the dt/2 and dt/4 errors is about 33, consistent with order 5. The x87 h=dt/8 solution is
therefore within about 3e-14 (torsion) of the exact solution of the semi-discrete ODE. The float64 h=dt/8
solution is within its round-off floor of about 1e-12.

### (a) Adaptive Radau (rt.solve, Ns=20, Nf=32) against the converged fixed-step solution of the same discretisation

The comparator is the fixed float64 run with numpy-built matrices at h=dt/8, i.e. exactly rt_reference's matrices.

| run                                      | torsion (max; T_A) | combined (max; T_A) | radial (max) |
|------------------------------------------|--------------------|---------------------|--------------|
| rtol 1e-11 (= make_reference settings)   | 1.32e-11; 1.32e-11 | 2.20e-11 (T_B); 1.43e-11 | 6.7e-12 (Q) |
| rtol 1e-12, atol orig                    | 1.31e-11; 1.31e-11 | 6.69e-11 (T_B); 1.40e-11 | 3.9e-12   |
| rtol 1e-13, atol orig                    | 1.31e-11; 1.31e-11 | 5.19e-11 (T_B); 1.40e-11 | 3.9e-12   |
| rtol 1e-12, atol tight (0.1 rtol)        | 1.65e-12; 1.65e-12 | 1.41e-11; 2.1e-12   | 8.8e-13      |
| rtol 1e-13, atol tight                   | 1.13e-12; 2.8e-13  | 1.41e-12; 4.5e-13   | 5.6e-13      |

Excluding T_A, the rtol 1e-11 runs give 2.9e-12 (torsion), 2.2e-11 (combined) and 6.7e-12 (radial).

Successive-tolerance changes with atol orig (rtol 1e-11 vs 1e-12, and 1e-12 vs 1e-13) are 8e-12 and 9e-12
(torsion), 6.5e-11 and 6.5e-11 (combined), and 7e-12 and 3.6e-12 (radial). The adaptive solution plateaus at 1e-11
to 7e-11 and does not improve when rtol is lowered from 1e-11 to 1e-13.

The plateau is integrator error:

- The same discretisation integrated with a fixed-step order-5 method converges to 1e-13 or better.
- Round-off (float64 vs x87) is at most 1.2e-12.
- The plateau disappears when atol is tightened together with rtol: 1.4e-12 at rtol 1e-13.

Mechanism found here: rt_reference.solve sets atol = atol_scale/rtol*rtol = 1e-12 x scale whatever rtol is, so
lowering rtol below about 1e-11 does not tighten the error control.

### Spatial refinement Ns=48 vs Ns=64 (Nf=32)

This section covers the combined member; torsion rows are added below the table. Matrices are 40-digit (mp=1) for the fixed-step runs. The Radau runs use rt_reference's numpy-built
matrices.

Run times: Radau rtol 1e-11 took 147 s at Ns=48 and 1035 s at Ns=64. Fixed x87 runs took 64-207 s.

| comparison (combined member, max over the 12 observables)  | max      | T_B     | T_A     |
|------------------------------------------------------------|----------|---------|---------|
| Radau rtol 1e-11: Ns=48 vs Ns=64 (the "old plateau")      | 2.62e-11 | 1.86e-11| 2.62e-11|
| fixed x87 h=dt/16: Ns=48 vs Ns=64 (true spatial change)   | 8.7e-13  | 8.7e-13 | 2.3e-13 |
| fixed x87 h=dt/8:  Ns=48 vs Ns=64                          | 8.7e-13  | 8.7e-13 | 4.9e-13 |
| fixed x87 h=dt/8 vs dt/16, Ns=48 / Ns=64                   | 9.7e-14 / 5.8e-13 | 1.5e-14 / 9.3e-15 | 9.7e-14 / 5.8e-13 |
| round-off f64 vs x87, h=dt/16, Ns=48 / Ns=64               | 5.1e-12 / 6.0e-12 | 3.5e-12 / 6.0e-12 | 9.6e-13 / 2.2e-12 |
| fixed f64 h=dt/16: Ns=48 vs Ns=64                          | 7.1e-12  | 7.0e-12 | 2.6e-12 |
| Radau rtol 1e-11 Ns=48 vs x87 fixed h=dt/16 Ns=48          | 2.33e-11 | 1.71e-11| 2.33e-11|
| Radau rtol 1e-11 Ns=64 vs x87 fixed h=dt/16 Ns=64          | 2.79e-11 | 9.8e-12 | 2.79e-11|
| Ns=20 (x87, dt/8) vs Ns=64 (f64, dt/8): spatial error of the Ns=20 reference (context only) | 3.15e-8 | 3.15e-8 | 8.1e-9 |

Conclusions from this table:

- The 48-vs-64 change of 2.6e-11 seen with adaptive Radau rtol 1e-11 is reproduced; the claim was <= 2.5e-11.
- That change is almost entirely the adaptive integrator's error at each Ns, 2.3e-11 and 2.8e-11.
- With integrator error removed (x87, fixed step, converged in h to 1e-13), the 48-to-64 change is 8.7e-13.
- float64 round-off with the same fixed-step method is 5-6e-12 at Ns=48/64, larger than the 1.2e-12 at Ns=20
  (because of larger differentiation-matrix entries). Round-off is therefore not negligible at the 1e-12 level for
  large Ns, but it is 4-5 times below the plateau.
Torsion member (Radau rtol 1e-11 took 174 s at Ns=48 and 793 s at Ns=64; x87 fixed runs at h=dt/8):

| comparison                         | max      | T_A     |
|------------------------------------|----------|---------|
| Radau Ns=48 vs 64                  | 2.80e-11 | 2.80e-11|
| x87 fixed Ns=48 vs 64              | 5.5e-13  | 5.5e-13 |
| Radau vs x87 fixed, Ns=48          | 1.37e-11 | 1.37e-11|
| Radau vs x87 fixed, Ns=64          | 2.39e-11 | 2.39e-11|

- Context, not part of the claims: in the combined member the Ns=20 reference differs from Ns=64 by 3.15e-8 of peak
  in T_B (`c1/compare_ns.log`, last table; the torsion member was not compared at Ns=64 there). The spatial
  discretisation error of the published Ns=20/Nf=32 reference is far larger than any integrator or round-off
  effect discussed here.

### Verdict C1: PARTLY REPRODUCED

| sub-claim | claimed | measured here | status |
|---|---|---|---|
| fixed-step 5th-order, float64 vs x87 with 40-digit matrices, 12 observables, torsion/combined/radial | at most 1e-12 of peak | 1.15e-12 (torsion), 5.4e-13 (combined), 1.11e-12 (radial) at h=dt/8; at most 6.0e-13 at h=dt/2 and dt/4. Worst is p_b / sig_rr_b; T_A at most 2.2e-13 | reproduced to within rounding of the statement (worst 1.15e-12 vs 1e-12) |
| old plateau (about 1e-11; 48 vs 64 solid modes <= 2.5e-11) is adaptive-integrator error, not round-off | yes | Radau 48 vs 64: 2.6e-11. Same with fixed-step x87: 8.7e-13. Radau error at each Ns 2.3-2.8e-11. Round-off 1e-12 (Ns=20) to 6e-12 (Ns=64). At Ns=20, Radau rtol 1e-11/1e-12/1e-13 plateau at 1.3e-11 (torsion) and 2.2-6.7e-11 (combined), and drop to 1.4e-12 when atol is tightened with rtol | reproduced; mechanism identified: rt.solve keeps atol at 1e-12 x scale for every rtol |
| stored reference within 1.7e-11 of peak of the converged solution of the same discretisation | 1.7e-11 | regenerated with make_reference settings, scipy 1.8.0: 1.32e-11 (torsion), 2.20e-11 (combined, T_B), 6.7e-12 (radial) | not reproduced exactly: 2.2e-11 > 1.7e-11. No stored reference.json was available, so the original file could not be checked; scipy-version dependence is likely but unverified |
| T_A only bounded to about 4e-10 | about 4e-10 | T_A error of the rtol 1e-11 reference: 1.32e-11 (torsion), 1.43e-11 (combined); 2.3-2.8e-11 at Ns=48/64. Only the fixed-step run with h=dt=2.5e-3 reaches about 2e-10 in T_A | not reproduced. T_A is about 30 times better bounded here than claimed, so the 4e-10 bound is conservative, not wrong |

What (a)-(c) show:

- The same Ns=20/Nf=32 semi-discrete system integrated by an independent fixed-step Radau IIA converges in h at
  order 5. It is converged to about 3e-14 in x87.
- float64 and x87 trajectories of that method differ by at most 1.15e-12, so round-off is about 1e-12.
- The adaptive-Radau reference differs from the converged solution by 0.7-2.2e-11, and tightening rtol alone does
  not reduce this.

What they do not show:

- The exact numbers of the 4 Nov runs. Their scipy versions, the original reference.json and the 4 Nov scripts
  were not available.
- The x87 runs use mixed-precision Newton: the residual is in x87, the correction LU in float64. This converges to
  the x87 collocation solution, but it is not a fully x87 linear solve.
- No run used x87 for the adaptive Radau.

---------------------------------------------------------------------------------------------------------------

## Files (under `referenceChecks/`, except where marked)

- c2/: closed_form.py, refine_cf.py(.log), timedomain.py, compare_td.py(.log), cf_vs_td_M.py(.log), run_ref.py
  (ref_2e7.log, ref_2e8.log, ref_E2e+07.npz, ref_E2e+08.npz; the npz files are in the private evidence archive only), residuals.py, td_with_omegaB.py (td_omegaB_2e7.log),
  and stokes_rigid_ring_check_orig.py (an unmodified copy; private evidence archive only).
- c1/: rtgen.py, test_rtgen.py, radau_fixed.py, run_fixed.py, run_radau.py, compare.py (compare_main.log),
  compare_ns.py (compare_ns.log), batch*.sh/.log, and the npz results (private evidence archive only).
- Total wall time is about 1 h 50 min on 1-2 cores. The longest single jobs were the E=2e8 reference (808 s) and
  Radau Ns=64 (1035 s).
