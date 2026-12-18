import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import closed_form as cf
d = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cf_td.npz")); t = d["t"]; p = cf.make(2e8)
s64, H64 = d["sig_td64"], d["H_td64"]
print("TD48 vs TD64: sig %.2e H_f %.2e" % (np.max(np.abs(d["sig_td48"] - s64)) / np.max(np.abs(s64)), np.max(np.abs(d["H_td48"] - H64)) / np.max(np.abs(H64))))
for M in (16, 20, 24, 28, 32, 40):
    for nu_pts, pan in ((96, 8), (64, 16)):
        s, H = cf.closed_form(p, t, nu_pts=nu_pts, panels=pan, M=M, nr=0)
        print("CF M=%2d %3du x%2d vs TD64: sig %.3e  H_f %.3e" % (M, nu_pts, pan, np.max(np.abs(s - s64)) / np.max(np.abs(s64)), np.max(np.abs(H - H64)) / np.max(np.abs(H64))), flush=True)
