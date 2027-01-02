#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Rigid-ring limit of the reference solution (rt_reference.py).

With a stiff ring, a small rotation and no fluid convection, the fluid swirl is a Stokes layer driven by a known
wall rotation. Two separate solutions of this problem, a closed form (closed_form.py) and an eigenmode solution in
the time domain (timedomain.py), are compared with each other and with the reference.

The ring of the reference is stiff but not rigid. The eigenmode solution is therefore also driven by the wall
rotation of the reference itself: what then remains is not caused by the deformation of the ring.

Usage: checkStokesLayer.py [--full]     (--full adds the ring with E = 2e8 Pa)
"""
import os
import sys
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "scripts")]
import closed_form  # noqa: E402
import rt_reference as rt  # noqa: E402
import timedomain  # noqa: E402

NS = 16            # solid modes
T = np.linspace(0.05, 2.0, 40)


def params(E):
    return rt.Params(E=E, law="neoHookean", theta0=1e-3, Omega=3.0, T_ramp=1.0, ramp="Cinf", P0=0.0,
                     fluid_convection=False)


def report(text, a, b):
    """max_t |a - b| / max_t |b| of the wall shear traction and the fluid angular momentum."""
    e = [np.max(np.abs(x - y)) / np.max(np.abs(y)) for x, y in zip(a, b)]
    print("%-62s %.1e  %.1e" % (text, *e), flush=True)


def main():
    # the tolerance of the integrals in timedomain.py is below the round-off of the interpolated omega_B_dot
    warnings.simplefilter("ignore", IntegrationWarning)

    print("Differences over 0.05-2 s, relative to the peak: wall shear traction, fluid angular momentum")

    # the prescribed rotation, and hence the rigid-ring solution, does not depend on E
    p = params(2e8)

    def omega_A(s):
        return rt.rotation_drive(p, s)[1]

    def omega_A_dot(s):
        return rt.rotation_drive(p, s)[2]

    rigid = timedomain.solve_td(p, T, 64, omega_A, omega_A_dot)
    report("eigenmode solution: 48 against 64 nodes", timedomain.solve_td(p, T, 48, omega_A, omega_A_dot), rigid)
    report("closed form against eigenmode solution", closed_form.closed_form(p, T), rigid)

    for E in (2e7, 2e8) if "--full" in sys.argv[1:] else (2e7,):
        m, sol = rt.solve(params(E), T[-1], Ns=NS, Nf=32, rtol=1e-10, t_eval=T, max_wall=7200, dense=True)
        h = rt.history(m, sol)
        ref = (h["sig_rt_b"], h["H_f"])

        # interface rotation rate of the reference and its time derivative
        i = 4 * NS - 1

        def omega_B(s):
            return sol.sol(s)[i]

        def omega_B_dot(s):
            return m.rhs(s, sol.sol(s))[i] if s > 0 else 0.0

        report("E = %.0e Pa: reference against rigid ring" % E, ref, rigid)
        report("E = %.0e Pa: reference against its own wall rotation" % E, ref,
               timedomain.solve_td(p, T, 32, omega_B, omega_B_dot))


if __name__ == "__main__":
    main()
