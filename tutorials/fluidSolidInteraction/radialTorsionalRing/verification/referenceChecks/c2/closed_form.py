# SPDX-License-Identifier: GPL-3.0-or-later
# Derived from rt_reference.py / stokes_rigid_ring_check.py of the solids4foam tutorial radialTorsionalRing (GPL-3.0-or-later).
"""Vectorised closed form of the rigid-ring Stokes layer, with each quadrature exposed as a parameter
("orig" is the quadrature of stokes_rigid_ring_check.py):
  nu_pts / panels : Gauss-Legendre in u over [0, sqrt(t)] (orig: 48 points, 1 panel)
  M               : fixed-Talbot nodes (orig: 32)
  nr              : Gauss-Legendre points in r for H_f (orig: 60); nr=0 -> exact antiderivative
                    int x^2 I1(kx) = x^2 I2(kx)/k, int x^2 K1(kx) = -x^2 K2(kx)/k
Same physics: w^(r,s) = A I1(kr) + B K1(kr), w^(B)=B, mu(w' - w/r)=0 at c; drive omega_A (prescribed)."""
import sys, os, numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive, kve
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import rt_reference as rt

def make(E=2e8):
    p = rt.Params(E=E, law="neoHookean", theta0=1e-3, Omega=3.0, T_ramp=1.0, ramp="Cinf", P0=0.0, fluid_convection=False)
    return p

def coeffs(p, s):
    nu, B, c = p.nu_f, p.B, p.c
    k = np.sqrt(s / nu); a = k.real
    m11 = ive(1, k * B) * np.exp(a * (B - c)); m12 = kve(1, k * B)
    m21 = k * ive(0, k * c) - 2 * ive(1, k * c) / c
    m22 = (-k * kve(0, k * c) - 2 * kve(1, k * c) / c) * np.exp(-k * (c - B))
    det = m11 * m22 - m12 * m21
    At = B * m22 / det; Bt = -B * m21 / det
    return k, a, At, Bt

def Wfun(p, k, a, At, Bt, x):
    B, c = p.B, p.c
    return At * ive(1, k * x) * np.exp(a * (x - c)) + Bt * kve(1, k * x) * np.exp(-k * (x - B))

def G_sig(p, s):
    B, c, mu = p.B, p.c, p.mu_f
    k, a, At, Bt = coeffs(p, s)
    x = B
    W = Wfun(p, k, a, At, Bt, x)
    dW = At * k * (ive(0, k * x) - ive(1, k * x) / (k * x)) * np.exp(a * (x - c)) + Bt * k * (-kve(0, k * x) - kve(1, k * x) / (k * x)) * np.exp(-k * (x - B))
    return mu * (dW - W / B)

def G_H(p, s, nr=0):
    B, c, rho = p.B, p.c, p.rho_f
    k, a, At, Bt = coeffs(p, s)
    if nr == 0:
        Ic = c * c * ive(2, k * c) / k                       # times e^{a c}, absorbed in At scaling e^{-a c}
        IB = B * B * ive(2, k * B) * np.exp(a * (B - c)) / k
        Kc = c * c * kve(2, k * c) * np.exp(-k * (c - B)) / k
        KB = B * B * kve(2, k * B) / k
        return rho * (At * (Ic - IB) - Bt * (Kc - KB))
    gx, gw = leggauss(nr); xx = 0.5 * (c - B) * gx + 0.5 * (c + B); ww = 0.5 * (c - B) * gw
    sh = s.shape
    tot = np.zeros(sh, complex)
    for x, w in zip(xx, ww):
        tot += w * Wfun(p, k, a, At, Bt, x) * x * x
    return rho * tot

def talbot_nodes(tau, M):
    """returns s (len M), weights such that f(tau) = Re sum_k wts_k F(s_k)  (Abate-Valko fixed Talbot, as in orig)"""
    r = 2.0 * M / (5.0 * tau)
    th = np.arange(1, M) * np.pi / M
    sg = r * th * (1 / np.tan(th) + 1j)
    tk = th + (th / np.tan(th) - 1) / np.tan(th)
    s = np.concatenate(([r + 0j], sg))
    w = np.concatenate(([0.5 * np.exp(r * tau)], np.exp(tau * sg) * (1 + 1j * tk))) * r / M
    return s, w

def response(p, Gfun, t, nu_pts=48, panels=1, M=32):
    """q(t) = int_0^sqrt(t) 2u g(u^2) omega_A'(t-u^2) du, g = L^-1[G/s]"""
    gx, gw = leggauss(nu_pts)
    umax = np.sqrt(t); edges = np.linspace(0, umax, panels + 1)
    us, ws = [], []
    for j in range(panels):
        h = edges[j + 1] - edges[j]
        us.append(edges[j] + 0.5 * h * (gx + 1)); ws.append(0.5 * h * gw)
    u = np.concatenate(us); w = np.concatenate(ws)
    S = []; Wt = []
    for ui in u:
        s, wt = talbot_nodes(ui * ui, M); S.append(s); Wt.append(wt)
    S = np.array(S); Wt = np.array(Wt)
    F = Gfun(S) / S
    g = (Wt * F).real.sum(axis=1)
    aA = np.array([rt.rotation_drive(p, t - ui * ui)[2] for ui in u])
    return float(np.sum(w * 2.0 * u * g * aA))

def closed_form(p, t, nu_pts=48, panels=1, M=32, nr=0):
    sig = np.array([response(p, lambda s: G_sig(p, s), tt, nu_pts, panels, M) for tt in t])
    Hf = np.array([response(p, lambda s: G_H(p, s, nr), tt, nu_pts, panels, M) for tt in t])
    return sig, Hf
