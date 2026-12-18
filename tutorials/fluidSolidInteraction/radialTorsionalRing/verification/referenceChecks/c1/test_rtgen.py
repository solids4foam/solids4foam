import sys, os, numpy as np
sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); sys.path.insert(1, os.path.dirname(H))
import rt_reference as rt, rtgen
rng = np.random.default_rng(1)
for th, P0 in ((0.1, 0.0), (0.0, -3000.0), (0.1, -3000.0)):
    p = rt.Params(theta0=th, Omega=3.0, P0=P0, T_ramp=1.0, ramp="Cinf")
    m = rt.Model(p, 20, 32)
    y = rng.standard_normal(m.n) * np.concatenate((np.full(20, 1e-3), np.full(20, 1e-2), np.full(20, 1e-2), np.full(20, 1e-1), np.full(31, 1e-1)))
    t = 0.637
    f0 = m.rhs(t, y); d = m.diagnostics(t, y); o0 = np.array([d[k] for k in rtgen.OBS])
    for F, mp in ((np.float64, False), (np.float64, True), (np.longdouble, True)):
        g = rtgen.GModel(th, P0, 20, 32, F=F, mp=mp)
        f1 = g.rhs(F(t), y.astype(F)); o1 = g.obs(F(t), y.astype(F))
        assert f1.dtype == F and o1.dtype == F
        print("th %.1f P0 %6.0f %-11s mp=%d: max|rhs diff|/max|rhs| %.2e   obs rel diff max %.2e" % (th, P0, F.__name__, mp,
              np.max(np.abs(f1 - f0)) / np.max(np.abs(f0)), np.max(np.abs(o1 - o0) / np.maximum(np.abs(o0), 1e-300))))
g = rtgen.GModel(0.1, 0, 20, 32, F=np.float64, mp=False); gm = rtgen.GModel(0.1, 0, 20, 32, F=np.longdouble, mp=True)
print("matrix diffs numpy-built vs 40-digit: Ds %.2e  Dxi %.2e  wq %.2e  wxi %.2e" % tuple(float(np.max(np.abs(a - b)) / np.max(np.abs(b))) for a, b in ((g.Ds, gm.Ds), (g.Dxi, gm.Dxi), (g.wq, gm.wq), (g.wxi, gm.wxi))))
