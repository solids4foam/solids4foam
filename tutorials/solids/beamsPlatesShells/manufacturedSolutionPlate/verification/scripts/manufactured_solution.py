#!/usr/bin/env python3
"""Manufactured solution of the manufacturedSolutionPlate tutorial.

The manufactured deflection is

    w = w0 [a (x/L)^2 + b (x/L)^3 + (x/L)^4] cos(pi y / W),

with a and b chosen so that the bending moment and the Kirchhoff shear force
vanish on the free edge x = L; w and its slope vanish on the clamped edge
x = 0, and the cosine makes y = 0 and y = W symmetry lines.

The tutorial itself sets the load and writes the exact fields with the
utility src/setManufacturedPlateSolution of the case. This module is the
implementation of the same solution for the verification study, which
evaluates it at the cell centres and at the boundary edges; the study checks
that the two implementations agree.
"""

from __future__ import annotations

import math

# Plate dimensions and material, as in constant/ and system/blockMeshDict
L = 10.0
W = 10.0
H = 0.1
E = 2e11
NU = 0.3
D = E * H**3 / (12.0 * (1.0 - NU**2))

# Deflection amplitude of the manufactured solution
W0 = 0.05


class Manufactured:
    """w = w0 f(x) cos(k y) with f a quartic satisfying the edge conditions."""

    def __init__(self, length: float, width: float, nu: float, w0: float):
        self.L, self.k, self.nu = length, math.pi / width, nu
        k, lam = self.k, length
        # f = a x^2 + b x^3 + c x^4 with c = 1 / L^4, and
        #   f'' - nu k^2 f = 0 and f''' - (2 - nu) k^2 f' = 0 at x = L
        c = 1.0 / lam**4
        a11 = 2.0 - nu * k * k * lam * lam
        a12 = 6.0 * lam - nu * k * k * lam**3
        r1 = -(12.0 * lam * lam - nu * k * k * lam**4) * c
        a21 = -(2.0 - nu) * k * k * 2.0 * lam
        a22 = 6.0 - (2.0 - nu) * k * k * 3.0 * lam * lam
        r2 = -(24.0 * lam - (2.0 - nu) * k * k * 4.0 * lam**3) * c
        det = a11 * a22 - a12 * a21
        a = (r1 * a22 - a12 * r2) / det
        b = (a11 * r2 - a21 * r1) / det
        fmax = max(abs(a * x * x + b * x**3 + c * x**4)
                   for x in (i * lam / 2000.0 for i in range(2001)))
        scale = w0 / fmax
        self.a, self.b, self.c = scale * a, scale * b, scale * c

    def f(self, x: float) -> float:
        return self.a * x * x + self.b * x**3 + self.c * x**4

    def df(self, x: float) -> float:
        return 2.0 * self.a * x + 3.0 * self.b * x * x + 4.0 * self.c * x**3

    def d2f(self, x: float) -> float:
        return 2.0 * self.a + 6.0 * self.b * x + 12.0 * self.c * x * x

    def d4f(self) -> float:
        return 24.0 * self.c

    def w(self, x: float, y: float) -> float:
        return self.f(x) * math.cos(self.k * y)

    def grad_w(self, x: float, y: float) -> tuple[float, float]:
        return (
            self.df(x) * math.cos(self.k * y),
            -self.k * self.f(x) * math.sin(self.k * y),
        )

    def laplacian_w(self, x: float, y: float) -> float:
        return (self.d2f(x) - self.k * self.k * self.f(x)) * math.cos(self.k * y)

    def M(self, x: float, y: float, D: float) -> float:
        return -D * self.laplacian_w(x, y)

    def p(self, x: float, y: float, D: float) -> float:
        k2 = self.k * self.k
        return D * (self.d4f() - 2.0 * k2 * self.d2f(x) + k2 * k2 * self.f(x)) * math.cos(self.k * y)
