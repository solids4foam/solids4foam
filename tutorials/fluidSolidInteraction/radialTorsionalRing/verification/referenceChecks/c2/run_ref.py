# Reference (rt_reference, current merged version) for the rigid-ring Stokes check, settings identical to stokes_rigid_ring_check.py (1 Nov)
import sys, os, time, numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import rt_reference as rt
E = float(sys.argv[1])
p = rt.Params(E=E, law="neoHookean", theta0=1e-3, Omega=3.0, T_ramp=1.0, ramp="Cinf", P0=0.0, fluid_convection=False)
te = np.linspace(0.05, 2.0, 40)
m, sol = rt.solve(p, 2.0, Ns=16, Nf=32, rtol=1e-10, t_eval=te, max_wall=2700)
h = rt.history(m, sol)
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ref_E%.0e.npz" % E), **h)
print("E=%.1e wall %.1f s nfev %d nsteps(t) %d" % (E, sol.wall, sol.nfev, sol.t.size))
