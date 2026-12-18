"""usage: run_radau.py member rtol [atol_mode]  -- rt_reference.solve exactly as make_reference.write_reference
(Ns=20, Nf=32, Radau, t_eval = k*0.0025, k=0..802), except rtol; atol_mode 'orig' (rt default: atol = 1e-12*scale,
independent of rtol) or 'tight' (atol_scale = rtol*1e-1, i.e. tightened with rtol)."""
import sys, os, numpy as np
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(1, os.path.dirname(H))
import rt_reference as rt, rtgen
CONFIGS = {"torsion": (0.1, 0.0), "radial": (0.0, -3000.0), "combined": (0.1, -3000.0)}
mem, rtol = sys.argv[1], float(sys.argv[2]); am = sys.argv[3] if len(sys.argv) > 3 else "orig"
Ns = int(sys.argv[4]) if len(sys.argv) > 4 else 20; Nf = int(sys.argv[5]) if len(sys.argv) > 5 else 32
tag = "" if (Ns, Nf) == (20, 32) else "_Ns%d_Nf%d" % (Ns, Nf)
th, P0 = CONFIGS[mem]
p = rt.Params(theta0=th, Omega=3.0, P0=P0, T_ramp=1.0, ramp="Cinf")
tt = np.arange(803) * 0.0025
kw = {} if am == "orig" else dict(atol_scale=rtol * 1e-1)
m, sol = rt.solve(p, tt[-1], Ns, Nf, rtol=rtol, t_eval=tt, max_wall=2700, **kw)
Hh = rt.history(m, sol)
O = np.array([Hh[k] for k in rtgen.OBS]).T
np.savez(os.path.join(H, "radau_%s_%g_%s%s.npz" % (mem, rtol, am, tag)), t=sol.t, Y=sol.y.T, O=O)
print(tag + " %s rtol %g atol %s: wall %.1fs nfev %d njev %d nlu %d" % (mem, rtol, am, sol.wall, sol.nfev, sol.njev, sol.nlu), flush=True)
