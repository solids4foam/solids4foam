# SPDX-License-Identifier: GPL-3.0-or-later
"""Closed form of the rigid-ring Stokes layer: the fluid swirl in B <= r <= c when the ring rotates as a
rigid body with the prescribed drive omega_A(t).

The Laplace transform of the response to a unit wall rotation rate is w^(r,s) = A I1(kr) + B K1(kr) with
w^(B) = B and mu (w' - w/r) = 0 at c. It is inverted with the fixed Talbot method (M nodes) and convolved with
omega_A'(t) by Gauss-Legendre quadrature in u = sqrt(tau) (nu_pts points on each of a number of panels). The
radial integral of the angular momentum H_f is exact: int x^2 I1(kx) = x^2 I2(kx)/k and
int x^2 K1(kx) = -x^2 K2(kx)/k. M much above 30 loses accuracy to cancellation in float64."""
import os
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive, kve
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import rt_reference as rt


def coeffs(p, s):
    nu, B, c = p.nu_f, p.B, p.c
    k = np.sqrt(s / nu)
    a = k.real
    m11 = ive(1, k * B) * np.exp(a * (B - c))
    m12 = kve(1, k * B)
    m21 = k * ive(0, k * c) - 2 * ive(1, k * c) / c
    m22 = (-k * kve(0, k * c) - 2 * kve(1, k * c) / c) * np.exp(-k * (c - B))
    det = m11 * m22 - m12 * m21
    At = B * m22 / det
    Bt = -B * m21 / det
    return k, a, At, Bt


def Wfun(p, k, a, At, Bt, x):
    B, c = p.B, p.c
    return At * ive(1, k * x) * np.exp(a * (x - c)) + Bt * kve(1, k * x) * np.exp(-k * (x - B))


def G_sig(p, s):
    B, c, mu = p.B, p.c, p.mu_f
    k, a, At, Bt = coeffs(p, s)
    x = B
    W = Wfun(p, k, a, At, Bt, x)
    dW = (At * k * (ive(0, k * x) - ive(1, k * x) / (k * x)) * np.exp(a * (x - c))
          + Bt * k * (-kve(0, k * x) - kve(1, k * x) / (k * x)) * np.exp(-k * (x - B)))
    return mu * (dW - W / B)


def G_H(p, s):
    B, c, rho = p.B, p.c, p.rho_f
    k, a, At, Bt = coeffs(p, s)
    Ic = c * c * ive(2, k * c) / k                       # times e^{a c}, absorbed in At scaling e^{-a c}
    IB = B * B * ive(2, k * B) * np.exp(a * (B - c)) / k
    Kc = c * c * kve(2, k * c) * np.exp(-k * (c - B)) / k
    KB = B * B * kve(2, k * B) / k
    return rho * (At * (Ic - IB) - Bt * (Kc - KB))


def talbot_nodes(tau, M):
    """returns s (len M), weights such that f(tau) = Re sum_k wts_k F(s_k)  (Abate-Valko fixed Talbot)"""
    r = 2.0 * M / (5.0 * tau)
    th = np.arange(1, M) * np.pi / M
    sg = r * th * (1 / np.tan(th) + 1j)
    tk = th + (th / np.tan(th) - 1) / np.tan(th)
    s = np.concatenate(([r + 0j], sg))
    w = np.concatenate(([0.5 * np.exp(r * tau)], np.exp(tau * sg) * (1 + 1j * tk))) * r / M
    return s, w


def response(p, Gfun, t, nu_pts, panels, M):
    """q(t) = int_0^sqrt(t) 2u g(u^2) omega_A'(t-u^2) du, g = L^-1[G/s]"""
    gx, gw = leggauss(nu_pts)
    umax = np.sqrt(t)
    edges = np.linspace(0, umax, panels + 1)
    us, ws = [], []
    for j in range(panels):
        h = edges[j + 1] - edges[j]
        us.append(edges[j] + 0.5 * h * (gx + 1))
        ws.append(0.5 * h * gw)
    u = np.concatenate(us)
    w = np.concatenate(ws)
    S = []
    Wt = []
    for ui in u:
        s, wt = talbot_nodes(ui * ui, M)
        S.append(s)
        Wt.append(wt)
    S = np.array(S)
    Wt = np.array(Wt)
    F = Gfun(S) / S
    g = (Wt * F).real.sum(axis=1)
    aA = np.array([rt.rotation_drive(p, t - ui * ui)[2] for ui in u])
    return float(np.sum(w * 2.0 * u * g * aA))


def closed_form(p, t, nu_pts=96, panels=8, M=24):
    """Shear traction at r = B and fluid angular momentum at the times t."""
    sig = np.array([response(p, lambda s: G_sig(p, s), tt, nu_pts, panels, M) for tt in t])
    Hf = np.array([response(p, lambda s: G_H(p, s), tt, nu_pts, panels, M) for tt in t])
    return sig, Hf
