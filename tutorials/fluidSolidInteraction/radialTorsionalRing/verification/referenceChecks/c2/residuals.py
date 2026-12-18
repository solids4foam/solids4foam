import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import closed_form as cf, rt_reference as rt
D = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(D, "cf_td.npz")); t = d["t"]; p = cf.make(2e8); B = p.B
sig_c, H_c = cf.closed_form(p, t, nu_pts=96, panels=8, M=24, nr=0)
sets = {"CF converged (96u x8, M24, exact r)": (sig_c, H_c), "TD N=64": (d["sig_td64"], d["H_td64"]), "CF orig (48u, M32, nr60)": (d["sig_cf_orig"], d["H_cf_orig"])}
for E in (2e7, 2e8):
    f = os.path.join(D, "ref_E%.0e.npz" % E)
    if not os.path.exists(f): print("missing", f); continue
    h = np.load(f); assert np.allclose(h["t"], t)
    wA = np.array([rt.rotation_drive(p, x)[1] for x in t])
    print("\nE = %.0e: max|b-B| %.2e m; max|omega_B-omega_A|/max|omega_A| %.3e; max|alpha_B-alpha_A|/max|alpha_A| %.3e" % (E, np.max(np.abs(h["b"] - B)),
          np.max(np.abs(h["omega_B"] - wA)) / np.max(np.abs(wA)), np.max(np.abs(h["alpha_B"] - h["alpha_A"])) / np.max(np.abs(h["alpha_A"]))))
    for nm, (s, H) in sets.items():
        r = [np.max(np.abs(h[k] - v)) / np.max(np.abs(v)) for k, v in (("sig_rt_b", s), ("T_B", B * B * s), ("H_f", H))]
        print("  vs %-36s sig_rt %.3e  T_B %.3e  H_f %.3e" % (nm, *r))
