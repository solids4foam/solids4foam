"""usage: run_fixed.py member dtype(f64|ld) mp(0|1) nsub   -> h = 0.0025/nsub, t in [0, 2.005]; writes fixed_<member>_<dtype>_mp<mp>_n<nsub>.npz"""
import sys, os, numpy as np
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(1, os.path.dirname(H))
import rtgen, radau_fixed as rf, mpmath as mpm
CONFIGS = {"torsion": ("0.1", "0"), "radial": ("0", "-3000"), "combined": ("0.1", "-3000")}
mem, dt, mp, nsub = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
Ns = int(sys.argv[5]) if len(sys.argv) > 5 else 20; Nf = int(sys.argv[6]) if len(sys.argv) > 6 else 32
tag = "" if (Ns, Nf) == (20, 32) else "_Ns%d_Nf%d" % (Ns, Nf)
F = np.longdouble if dt == "ld" else np.float64
if dt == "ld" and np.finfo(np.longdouble).eps > 1e-18:
    sys.exit("np.longdouble is not x87 extended precision on this platform; the ld runs need x86_64")
th, P0 = CONFIGS[mem]
mF = rtgen.GModel(th, P0, Ns, Nf, F=F, mp=bool(mp)); m64 = rtgen.GModel(th, P0, Ns, Nf, F=np.float64, mp=bool(mp))
# component scales (as rt_reference.solve atol scaling)
thf = max(float(th), 1e-30); G, lam = float(m64.G), float(m64.lam)
ua = max(abs(float(P0)) / (lam + 2 * G) * 0.5, thf * 1e-2, 1e-30); Ls = max(thf * 3.0, ua * 10)
sc = np.concatenate((np.full(Ns, ua), np.full(Ns, max(thf, ua)), np.full(Ns, ua * 10), np.full(Ns, max(thf, ua) * 10), np.full(Nf - 1, Ls)))
nsteps = 802 * nsub   # to t = 2.005 = 802 * 0.0025
h = mpm.mpf("0.0025") / nsub
t, Y, st = rf.integrate(m64, mF, h, nsteps, nsub, sc)
O = np.array([mF.obs(t[k], Y[k]) for k in range(t.size)])
np.savez(os.path.join(H, "fixed_%s_%s_mp%d_n%d%s.npz" % (mem, dt, mp, nsub, tag)), t=t.astype(np.float64), Y=Y.astype(np.float64), O=O.astype(np.float64),
         Ohi=O.astype(np.longdouble).astype(np.float64), Olo=(O.astype(np.longdouble) - O.astype(np.float64).astype(np.longdouble)).astype(np.float64))
print(tag + " %s %s mp=%d nsub=%d h=%.3e: wall %.1fs, mean Newton it %.2f max %d" % (mem, dt, mp, nsub, float(h), st["wall"], st["mean_it"], st["max_it"]), flush=True)
