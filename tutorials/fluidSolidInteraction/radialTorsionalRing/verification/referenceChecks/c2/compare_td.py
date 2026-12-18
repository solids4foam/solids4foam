import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import closed_form as cf, timedomain as td
p = cf.make(2e8); t = np.linspace(0.05, 2.0, 40)
t0 = time.time(); sig_cf, H_cf = cf.closed_form(p, t, nu_pts=96, panels=8, M=32, nr=0); print("closed form (96u x8, M32, exact r) %.1fs" % (time.time() - t0))
sig_o, H_o = cf.closed_form(p, t, nu_pts=48, panels=1, M=32, nr=60)
out = dict(t=t, sig_cf=sig_cf, H_cf=H_cf, sig_cf_orig=sig_o, H_cf_orig=H_o)
for N in (24, 32, 48, 64):
    t0 = time.time(); s, H, lam = td.solve_td(p, t, N)
    out["sig_td%d" % N] = s; out["H_td%d" % N] = H
    print("TD N=%2d (%5.1fs, lam in [%.3e, %.3e]): max|TD-CF|/peak: sig %.3e  H_f %.3e" % (N, time.time() - t0, lam.min(), lam.max(),
          np.max(np.abs(s - sig_cf)) / np.max(np.abs(sig_cf)), np.max(np.abs(H - H_cf)) / np.max(np.abs(H_cf))), flush=True)
s = out["sig_td64"]; H = out["H_td64"]
print("orig closed form vs TD64: sig %.3e  H_f %.3e" % (np.max(np.abs(s - sig_o)) / np.max(np.abs(s)), np.max(np.abs(H - H_o)) / np.max(np.abs(H))))
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cf_td.npz"), **out)
