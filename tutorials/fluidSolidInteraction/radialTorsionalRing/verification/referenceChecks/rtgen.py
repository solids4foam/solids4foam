# SPDX-License-Identifier: GPL-3.0-or-later
# Derived from ../scripts/rt_reference.py
"""dtype-generic re-implementation of rt_reference.Model.rhs / diagnostics for the benchmark members
(neoHookean, fluid, convection on, ramped_sine torsion, Cinf ramp, ramp_hold pressure, no defects).
Every constant and every spectral matrix is built in the working dtype F; with mp=True the GLL / Chebyshev
nodes, weights, differentiation matrices, the parameters (0.3, 2/3, ...) are computed with mpmath at 40 digits
and rounded once to F.  Works for F = np.float64 and np.longdouble (x87 80-bit)."""
import numpy as np
import mpmath as mpm

OBS = ("alpha_B", "omega_B", "T_B", "sig_rt_b", "T_A", "H_f", "H_s", "u_B", "Q", "p_b", "sig_rr_b", "sig_nv_b")


def _toF(v, F):
    if F is np.float64:
        return np.float64(float(v))
    hi = float(v)
    lo = float(v - mpm.mpf(hi))
    return F(hi) + F(lo)


def gll_mp(N, F):
    mpm.mp.dps = 40
    PN = np.polynomial.legendre.Legendre.basis(N)
    x0 = np.sort(PN.deriv().roots().real)
    def leg(x):
        p0, p1 = mpm.mpf(1), x
        for k in range(2, N + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = N * (x * p1 - p0) / (x * x - 1)
        ddp = (2 * x * dp - N * (N + 1) * p1) / (1 - x * x)
        return p1, dp, ddp
    xs = [mpm.mpf(-1)]
    for xi in x0:
        x = mpm.mpf(xi)
        for _ in range(60):
            _, dp, ddp = leg(x)
            dx = dp / ddp
            x -= dx
            if abs(dx) < mpm.mpf(10) ** -38: break
        else:
            raise RuntimeError("gll_mp: node not converged")
        xs.append(x)
    xs.append(mpm.mpf(1))
    def PNv(x):
        p0, p1 = mpm.mpf(1), x
        for k in range(2, N + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        return p1
    Pv = [PNv(x) for x in xs]
    w = [mpm.mpf(2) / (N * (N + 1) * P * P) for P in Pv]
    D = [[(Pv[i] / (Pv[j] * (xs[i] - xs[j])) if i != j else mpm.mpf(0)) for j in range(N + 1)]
         for i in range(N + 1)]
    D[0][0] = -mpm.mpf(N * (N + 1)) / 4
    D[N][N] = mpm.mpf(N * (N + 1)) / 4
    return xs, w, D


def cheb_mp(N, F):
    mpm.mp.dps = 40
    x = [-mpm.cos(mpm.pi * k / N) for k in range(N + 1)]
    cc = [(2 if k in (0, N) else 1) * (-1) ** k for k in range(N + 1)]
    D = [[(mpm.mpf(cc[i]) / cc[j] / (x[i] - x[j]) if i != j else mpm.mpf(0)) for j in range(N + 1)]
         for i in range(N + 1)]
    for i in range(N + 1):
        D[i][i] = -mpm.fsum(D[i][j] for j in range(N + 1) if j != i)
    th = [mpm.pi * k / N for k in range(N + 1)]
    w = [mpm.mpf(0)] * (N + 1)
    v = [mpm.mpf(1)] * (N - 1)
    if N % 2 == 0:
        w[0] = w[N] = mpm.mpf(1) / (N * N - 1)
        for kk in range(1, N // 2):
            v = [v[i] - 2 * mpm.cos(2 * kk * th[i + 1]) / (4 * kk * kk - 1) for i in range(N - 1)]
        v = [v[i] - mpm.cos(N * th[i + 1]) / (N * N - 1) for i in range(N - 1)]
    else:
        w[0] = w[N] = mpm.mpf(1) / (N * N)
        for kk in range(1, (N - 1) // 2 + 1):
            v = [v[i] - 2 * mpm.cos(2 * kk * th[i + 1]) / (4 * kk * kk - 1) for i in range(N - 1)]
    for i in range(1, N):
        w[i] = 2 * v[i - 1] / N
    return x, D, w


class GModel:
    def __init__(self, theta0, P0, Ns=20, Nf=32, F=np.float64, mp=True, E="2e4", nu_s="0.3"):
        mpm.mp.dps = 40
        self.F = F
        self.Ns, self.Nf = Ns, Nf
        T = lambda v: _toF(mpm.mpf(v), F)
        A, B, c = mpm.mpf("0.5"), mpm.mpf(1), mpm.mpf(2)
        Em, nm = mpm.mpf(E), mpm.mpf(nu_s)
        Gm = Em / (2 * (1 + nm))
        lm = Em * nm / ((1 + nm) * (1 - 2 * nm))
        km = lm + mpm.mpf(2) / 3 * Gm
        self.A, self.B, self.c = T(A), T(B), T(c)
        self.G, self.lam, self.kappa = _toF(Gm, F), _toF(lm, F), _toF(km, F)
        self.rho_s, self.rho_f, self.mu_f = T(1000), T(1000), T(300)
        self.nu_f = _toF(mpm.mpf(300) / 1000, F)
        self.theta0 = _toF(mpm.mpf(theta0), F)
        self.P0 = _toF(mpm.mpf(P0), F)
        self.Omega = T(3)
        self.Tr = T(1)
        self.m23 = _toF(mpm.mpf(-2) / 3, F)
        if mp:
            x, w, D = gll_mp(Ns, F)
            xc, Dc, wc = cheb_mp(Nf, F)
            arr = lambda L: np.array([_toF(v, F) for v in L], dtype=F)
            mat = lambda L: np.array([[_toF(v, F) for v in row] for row in L], dtype=F)
            hR = (B - A) / 2
            self.R = arr([A + hR * (xi + 1) for xi in x])
            self.wq = arr([wi * hR for wi in w])
            self.Ds = mat([[d / hR for d in row] for row in D])
            self.Ms = arr([1000 * wi * hR * (A + hR * (xi + 1)) for xi, wi in zip(x, w)])
            self.xi = arr([(v + 1) / 2 for v in xc])
            self.Dxi = mat([[2 * d for d in row] for row in Dc])
            self.wxi = arr([v / 2 for v in wc])
        else:   # identical construction to rt_reference (float64 numpy)
            import rt_reference as rt  # the caller puts ../scripts on sys.path
            x, w, D = rt.gll(Ns)
            hR = 0.5 * (1.0 - 0.5)
            self.R = 0.5 + hR * (x + 1.0)
            self.wq = w * hR
            self.Ds = D / hR
            self.Ms = 1000.0 * self.wq * self.R
            xi, Dc, wc = rt.cheb(Nf)
            self.xi = 0.5 * (xi + 1.0)
            self.Dxi = 2.0 * Dc
            self.wxi = 0.5 * wc
        self.n = 4 * Ns + Nf - 1
        self.one = F(1)

    def ramp(self, t):
        F = self.F
        tau = t / self.Tr
        if tau <= 0: return F(0), F(0), F(0)
        if tau >= 1: return F(1), F(0), F(0)
        x, y = tau, 1 - tau
        f, g = np.exp(-1 / x), np.exp(-1 / y)
        f1, g1 = f / x**2, -g / y**2
        f2, g2 = f * (1 / x**4 - 2 / x**3), g * (1 / y**4 - 2 / y**3)
        D = f + g
        S = f / D
        N = f1 * g - f * g1
        S1 = N / D**2
        N1 = f2 * g - f * g2
        D1 = f1 + g1
        S2 = (N1 * D - 2 * N * D1) / D**3
        return S, S1 / self.Tr, S2 / self.Tr**2

    def drive(self, t):
        F = self.F
        if self.theta0 == 0:
            z = F(0)
            return z, z, z
        S, S1, S2 = self.ramp(t)
        W = self.Omega
        s, co = np.sin(W * t), np.cos(W * t)
        th = self.theta0
        return th * S * s, th * (S1 * s + S * W * co), th * (S2 * s + 2 * S1 * W * co - S * W * W * s)

    def pc(self, t):
        if self.P0 == 0: return self.F(0)
        return self.P0 * self.ramp(t)[0]

    def unpack(self, y, t):
        Ns, F = self.Ns, self.F
        aA, adA, _ = self.drive(t)
        z = np.zeros(1, F)
        u = np.concatenate((z, y[0:Ns]))
        al = np.concatenate(([aA], y[Ns:2 * Ns])).astype(F)
        v = np.concatenate((z, y[2 * Ns:3 * Ns]))
        om = np.concatenate(([adA], y[3 * Ns:4 * Ns])).astype(F)
        return u, al, v, om, y[4 * Ns:]

    def forces(self, u, al):
        R, Ds, wq, G, kappa = self.R, self.Ds, self.wq, self.G, self.kappa
        phi = R + u
        e1 = Ds @ u
        e2 = u / R
        alp = Ds @ al
        g = phi * alp
        a = 1 + e1
        h = 1 + e2
        a2m1 = e1 * (2 + e1)
        h2m1 = e2 * (2 + e2)
        g2 = g * g
        Jm1 = e1 + e2 + e1 * e2
        J = 1 + Jm1
        J23 = np.exp(self.m23 * np.log1p(Jm1))
        hyd = kappa * Jm1 * (J + 1) / 2
        t_rr = G * J23 * (2 * a2m1 - h2m1 - g2) / 3 + hyd
        t_tt = G * J23 * (2 * h2m1 + 2 * g2 - a2m1) / 3 + hyd
        t_rt = G * J23 * a * g
        PrR = t_rr / a
        PtR = t_rt / a
        PtT = (t_tt - t_rt * g / a) / h
        wR = wq * R
        Gphi = Ds.T @ (wR * PrR) + wR * (PtT / R + PtR * alp)
        Gal = Ds.T @ (wR * PtR * phi)
        return phi, Gphi, Gal

    def fluid(self, t, b, vB, omB, Li):
        Nf, c, rho, mu = self.Nf, self.c, self.rho_f, self.mu_f
        ell = c - b
        L = np.concatenate(([b * b * omB], Li, [b * 0])).astype(self.F)
        row = self.Dxi[Nf] / ell
        L[Nf] = -np.dot(row[:Nf], L[:Nf]) / (row[Nf] - 2 / c)
        Q = b * vB
        r = b + self.xi * ell
        Lr = (self.Dxi @ L) / ell
        Iw = ell * np.dot(self.wxi, L**2 / r**3)
        pc = self.pc(t)
        lnr = np.log(c / b)
        p_b_wo = pc + rho * (vB * vB * lnr + Q * Q * (1 / c**2 - 1 / b**2) / 2) - rho * Iw
        sig_nv = -2 * mu * Q / b**2
        F_r0 = b * (-p_b_wo + sig_nv)
        m_add = rho * b * b * lnr
        sig_rt = mu * (Lr[0] / b - 2 * L[0] / b**2)
        T_B = b * b * sig_rt
        return L, ell, Q, r, Lr, F_r0, m_add, T_B, p_b_wo, sig_nv, sig_rt, lnr

    def rhs(self, t, y):
        u, al, v, om, Li = self.unpack(y, t)
        phi, Gphi, Gal = self.forces(u, al)
        b, vB, omB = phi[-1], v[-1], om[-1]
        L, ell, Q, r, Lr, F_r0, m_add, T_B, *_ = self.fluid(t, b, vB, omB, Li)
        M = self.Ms
        vdot = (M[1:] * phi[1:] * om[1:] ** 2 - Gphi[1:]) / M[1:]
        vdot[-1] = (M[-1] * phi[-1] * om[-1] ** 2 - Gphi[-1] + F_r0) / (M[-1] + m_add)
        rhs_t = -Gal[1:] - 2 * M[1:] * phi[1:] * v[1:] * om[1:]
        rhs_t[-1] += T_B
        omdot = rhs_t / (M[1:] * phi[1:] ** 2)
        Lrr = (self.Dxi @ Lr) / ell
        Ldot = (-(Q / r) + vB * (1 - self.xi)) * Lr + self.nu_f * (Lrr - Lr / r)
        return np.concatenate((v[1:], om[1:], vdot, omdot, Ldot[1:self.Nf]))

    def obs(self, t, y):
        Ns = self.Ns
        u, al, v, om, Li = self.unpack(y, t)
        phi, Gphi, Gal = self.forces(u, al)
        b, vB, omB = phi[-1], v[-1], om[-1]
        L, ell, Q, r, Lr, F_r0, m_add, T_B, p_b_wo, sig_nv, sig_rt, lnr = self.fluid(t, b, vB, omB, Li)
        yd = self.rhs(t, y)
        vdotB = yd[3 * Ns - 1]
        M = self.Ms
        add = self.drive(t)[2]
        T_A = M[0] * (phi[0] ** 2 * add + 2 * phi[0] * v[0] * om[0]) + Gal[0]
        sig_rr_b = (F_r0 - m_add * vdotB) / b
        p_b = p_b_wo + self.rho_f * b * vdotB * lnr
        H_s = np.sum(M * phi**2 * om)
        H_f = self.rho_f * ell * np.dot(self.wxi, L * r)
        d = dict(alpha_B=al[-1], omega_B=omB, T_B=T_B, sig_rt_b=sig_rt, T_A=T_A, H_f=H_f, H_s=H_s, u_B=b - self.B, Q=Q,
                 p_b=p_b, sig_rr_b=sig_rr_b, sig_nv_b=sig_nv)
        return np.array([d[k] for k in OBS], dtype=self.F)
