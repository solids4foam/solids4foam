# SPDX-License-Identifier: GPL-3.0-or-later
"""Time-domain solver of the linear swirl problem in the annulus B<=r<=c:
   w_t = nu (w_rr + w_r/r - w/r^2),  w(B,t) = B omega(t),  mu (w_r - w/r) = 0 at r = c,  w(r,0)=0.
Lifting w = r omega(t) + v (rigid rotation satisfies PDE and both BCs exactly):
   v_t = nu L v - r omega'(t),  v(B)=0,  v_r - v/r = 0 at c.
Chebyshev collocation in r (own cheb, N points), boundary rows eliminated, exact modal time integration:
   A = V diag(lam) V^-1, a_k(t) = beta_k int_0^t exp(lam_k (t-s)) omega'(s) ds  (scipy quad, epsabs tiny).
No Laplace transform, no Talbot, no Bessel functions, and no code shared with closed_form.py."""
import numpy as np
from scipy.integrate import quad


def cheb(N):
    k = np.arange(N + 1)
    x = np.cos(np.pi * k / N)
    cc = np.ones(N + 1)
    cc[0] = cc[-1] = 2
    cc *= (-1.0) ** k
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(cc, 1 / cc) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(1))
    # Clenshaw-Curtis weights
    th = np.pi * k / N
    w = np.zeros(N + 1)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = w[N] = 1 / (N**2 - 1)
        for kk in range(1, N // 2): v -= 2 * np.cos(2 * kk * th[1:-1]) / (4 * kk**2 - 1)
        v -= np.cos(N * th[1:-1]) / (N**2 - 1)
    else:
        w[0] = w[N] = 1 / N**2
        for kk in range(1, (N - 1) // 2 + 1): v -= 2 * np.cos(2 * kk * th[1:-1]) / (4 * kk**2 - 1)
    w[1:-1] = 2 * v / N
    return x, D, w


def solve_td(p, t, N, omega, omega_dot):
    """Shear traction at r = B and fluid angular momentum at the times t, for the wall rotation rate omega(t)."""
    B, c, nu, mu, rho = p.B, p.c, p.nu_f, p.mu_f, p.rho_f
    x, D, wcc = cheb(N)                   # x from +1 to -1
    r = 0.5 * (c - B) * (x + 1) + B       # r[0]=c, r[N]=B
    D1 = D * 2 / (c - B)
    D2 = D1 @ D1
    wr = wcc * 0.5 * (c - B)
    Lop = D2 + np.diag(1 / r) @ D1 - np.diag(1 / r**2)
    # unknowns v[1..N-1]; v[N]=0 (r=B); v[0] from Robin row: D1[0].v - v0/c = 0
    I = np.arange(1, N)
    # v0 = -(D1[0,I].vI)/(D1[0,0]-1/c)
    e = -D1[0, I] / (D1[0, 0] - 1 / c)     # v0 = e . vI
    A = nu * (Lop[np.ix_(I, I)] + np.outer(Lop[I, 0], e))
    lam, V = np.linalg.eig(A)
    assert np.max(np.abs(lam.imag)) < 1e-8 * np.max(np.abs(lam)), "complex eigenvalues"
    lam = lam.real
    V = V.real
    beta = np.linalg.solve(V, -r[I])
    sig = np.zeros(t.size)
    Hf = np.zeros(t.size)
    for j, tt in enumerate(t):
        J = np.zeros(lam.size)
        for k, lk in enumerate(lam):
            pts = [tt - x_ for x_ in (1 / abs(lk), 5 / abs(lk), 20 / abs(lk)) if 0 < tt - x_ < tt]
            pts = sorted(set(pts + [min(1.0, tt)]))
            pts = [q for q in pts if 0 < q < tt]
            J[k] = quad(lambda s: np.exp(lk * (tt - s)) * omega_dot(s), 0, tt, points=pts or None,
                        limit=500, epsabs=1e-15, epsrel=1e-13)[0]
        vI = V @ (beta * J)
        v = np.zeros(N + 1)
        v[I] = vI
        v[0] = e @ vI
        w = r * omega(tt) + v
        sig[j] = mu * ((D1 @ w)[N] - w[N] / B)
        Hf[j] = rho * np.sum(wr * w * r * r)
    return sig, Hf
