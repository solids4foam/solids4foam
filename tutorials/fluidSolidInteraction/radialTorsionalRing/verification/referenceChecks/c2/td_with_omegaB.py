"""Attribution check: drive the independent time-domain swirl solver with the reference's OWN interface
rotation rate omega_B(t) (dense output of the same rt.solve run; d omega_B/dt from the model RHS) instead of the
prescribed omega_A(t).  If the reference-vs-closed-form residual is due to ring compliance only, it should collapse."""
import sys, os, numpy as np
sys.dont_write_bytecode = True
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D); sys.path.insert(1, os.path.dirname(D))
import rt_reference as rt, timedomain as td
E = float(sys.argv[1])
p = rt.Params(E=E, law="neoHookean", theta0=1e-3, Omega=3.0, T_ramp=1.0, ramp="Cinf", P0=0.0, fluid_convection=False)
te = np.linspace(0.05, 2.0, 40); Ns = 16
m, sol = rt.solve(p, 2.0, Ns=Ns, Nf=32, rtol=1e-10, t_eval=te, max_wall=2700, dense=True)
h = rt.history(m, sol)
od = lambda s: m.rhs(s, sol.sol(s))[4 * Ns - 1] if s > 0 else 0.0
# omega_B itself is needed for the lifting: w = r omega_B + v ; wrap the drive
class P2: pass
import types
p2 = rt.Params(**{**p.__dict__})
orig_drive = rt.rotation_drive
def drive_B(pp, s):
    if pp is p2:
        y = sol.sol(s) if s > 0 else np.zeros(m.n)
        return y[2 * Ns - 1], y[4 * Ns - 1], od(s)
    return orig_drive(pp, s)
td.rt.rotation_drive = drive_B
sig, Hf, lam = td.solve_td(p2, te, N=32, omega_dot=od)
td.rt.rotation_drive = orig_drive
sigA, HfA, _ = td.solve_td(p, te, N=32)
for nm, (s, H) in (("TD driven by omega_A (prescribed)", (sigA, HfA)), ("TD driven by reference omega_B", (sig, Hf))):
    print("E=%.0e %-36s max|ref-TD|/peak: sig_rt %.3e  T_B %.3e  H_f %.3e" % (E, nm, np.max(np.abs(h["sig_rt_b"] - s)) / np.max(np.abs(s)),
          np.max(np.abs(h["T_B"] - p.B**2 * s)) / np.max(np.abs(p.B**2 * s)), np.max(np.abs(h["H_f"] - H)) / np.max(np.abs(H))), flush=True)
