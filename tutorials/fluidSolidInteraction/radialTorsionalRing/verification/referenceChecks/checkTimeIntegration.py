#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Time-integration, round-off and spatial-resolution errors of the reference solution (rt_reference.py).

The reference uses an adaptive Radau integrator, 20 solid modes and 32 fluid nodes. It is compared with a separate
implementation of the same equations (rtgen.py), integrated with a fixed-step Radau IIA method of order 5
(radau_fixed.py) on the time grid of the reference.

Usage: checkTimeIntegration.py [--full]

The matrices of the reference are built in double precision; the solution with them is compared with
the solution with matrices built with 40 digits.

--full adds the round-off check, which needs a platform whose np.longdouble is the x87 80-bit type (x86_64), and
the comparisons with more solid modes and fluid nodes. Needs numpy, scipy and mpmath.
"""
import os
import sys

import mpmath as mpm
import numpy as np
import scipy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..", "scripts")]
import radau_fixed  # noqa: E402
import rt_reference as rt  # noqa: E402
import rtgen  # noqa: E402

DRIVES = {"torsion": ("0.1", "0"), "radial": ("0", "-3000"), "combined": ("0.1", "-3000")}
DT = "0.0025"      # time step of the tutorial, at which the reference is stored
STEPS = 802        # up to t = 2.005 s, as in make_reference.py
NF = 32            # fluid nodes
X87 = np.finfo(np.longdouble).nmant == 63
equation_errors = {}     # largest error left by the Newton iteration, per number type and mesh


def params(drive):
    theta0, P0 = DRIVES[drive]
    return rt.Params(theta0=float(theta0), Omega=3.0, P0=float(P0), T_ramp=1.0, ramp="Cinf")


def adaptive(drive):
    """The reference, solved as in make_reference.py."""
    m, sol = rt.solve(params(drive), STEPS * float(DT), 20, NF, rtol=1e-11,
                      t_eval=np.arange(STEPS + 1) * float(DT))
    h = rt.history(m, sol)
    return np.array([h[k] for k in rtgen.OBS]).T


def fixed(drive, nsub, F=np.float64, exact=True, Ns=20, Nf=NF):
    """Fixed-step solution with the step DT/nsub in the number type F. exact: spectral matrices computed with 40
    digits and rounded once; otherwise the matrices of rt_reference."""
    theta0, P0 = DRIVES[drive]
    m = rtgen.GModel(theta0, P0, Ns, Nf, F=F, mp=exact)
    m64 = rtgen.GModel(theta0, P0, Ns, Nf, F=np.float64, mp=exact)
    # component scales, as for the absolute tolerance in rt_reference.solve
    th = max(float(theta0), 1e-30)
    ua = max(abs(float(P0)) / float(m64.lam + 2 * m64.G) * 0.5, th * 1e-2)
    scale = np.concatenate((np.full(Ns, ua), np.full(Ns, max(th, ua)), np.full(Ns, ua * 10),
                            np.full(Ns, max(th, ua) * 10), np.full(Nf - 1, max(th * 3.0, ua * 10))))
    t, Y, error = radau_fixed.integrate(m64, m, mpm.mpf(DT) / nsub, STEPS * nsub, nsub, scale)
    key = "%s, %d solid modes" % ("x87" if F is np.longdouble else "float64", Ns)
    equation_errors[key] = max(error, equation_errors.get(key, 0.0))
    return np.array([m.obs(t[k], Y[k]) for k in range(t.size)])


def difference(a, b):
    """max_t |a - b| / max_t |b| of the worst quantity, and its name; quantities that are zero are left out."""
    peak = np.max(np.abs(b), axis=0)
    used = np.flatnonzero(peak > 0)
    e = np.max(np.abs(a - b), axis=0)[used] / peak[used]
    i = int(np.argmax(e))
    return float(e[i]), rtgen.OBS[used[i]]


def report(text, drive, a, b):
    print("%-62s %-9s %.1e  (%s)" % (text, drive, *difference(a, b)), flush=True)


def check_rhs():
    """The two implementations of the equations at one arbitrary state."""
    y = np.random.default_rng(1).standard_normal(4 * 20 + NF - 1)
    y *= np.concatenate((np.full(20, 1e-3), np.full(40, 1e-2), np.full(20 + NF - 1, 1e-1)))
    for drive, (theta0, P0) in DRIVES.items():
        f = rt.Model(params(drive), 20, NF).rhs(0.637, y)
        g = rtgen.GModel(theta0, P0, 20, NF, F=np.float64, mp=False).rhs(0.637, y)
        print("%-62s %-9s %.1e" % ("right-hand side: rtgen against rt_reference", drive,
                                   np.max(np.abs(f - g)) / np.max(np.abs(f))), flush=True)


def main():
    full = "--full" in sys.argv[1:]
    print("Python %s, numpy %s, scipy %s, mpmath %s"
          % (sys.version.split()[0], np.__version__, scipy.__version__, mpm.__version__))
    print("Differences over 0-2 s, relative to the peak: the worst of %d quantities" % len(rtgen.OBS))
    check_rhs()
    if full and not X87:
        print("round-off check skipped: np.longdouble is not the x87 80-bit type on this platform")
    for drive in DRIVES:
        f8 = fixed(drive, 8, exact=False)
        report("fixed step: dt/4 against dt/8", drive, fixed(drive, 4, exact=False), f8)
        report("time integration: reference against fixed step dt/8", drive, adaptive(drive), f8)
        e8 = fixed(drive, 8)
        report("matrices: double precision against 40 digits", drive, f8, e8)
        if not full:
            continue
        if X87:
            report("round-off: float64 against x87, fixed step dt/8", drive, e8, fixed(drive, 8, np.longdouble))
        n64 = fixed(drive, 8, Ns=64)
        report("spatial resolution: 48 against 64 solid modes", drive, fixed(drive, 8, Ns=48), n64)
        report("spatial resolution: 20 against 64 solid modes", drive, e8, n64)
        report("spatial resolution: 32 against 48 fluid nodes", drive, e8, fixed(drive, 8, Nf=48))
    print("Largest error left in the equations of a time step, relative to the scale of each component:")
    for key, error in equation_errors.items():
        print("  %-60s %.1e" % (key, error))


if __name__ == "__main__":
    main()
