import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import closed_form as cf
p = cf.make(2e8)   # closed form does not depend on E (rigid ring, prescribed drive)
t = np.linspace(0.05, 2.0, 40)
B = p.B
runs = [("orig: 48u,1panel,M32,nr60", dict(nu_pts=48, panels=1, M=32, nr=60)),
        ("48u,M32,exact r", dict(nu_pts=48, panels=1, M=32, nr=0)),
        ("48u,M32,nr120", dict(nu_pts=48, panels=1, M=32, nr=120)),
        ("48u,M32,nr240", dict(nu_pts=48, panels=1, M=32, nr=240)),
        ("96u,M32,nr60", dict(nu_pts=96, panels=1, M=32, nr=60)),
        ("48u x4 panels,M32,exact", dict(nu_pts=48, panels=4, M=32, nr=0)),
        ("96u x4 panels,M32,exact", dict(nu_pts=96, panels=4, M=32, nr=0)),
        ("96u x8 panels,M32,exact", dict(nu_pts=96, panels=8, M=32, nr=0)),
        ("96u x8,M24,exact", dict(nu_pts=96, panels=8, M=24, nr=0)),
        ("96u x8,M48,exact", dict(nu_pts=96, panels=8, M=48, nr=0)),
        ("96u x8,M64,exact", dict(nu_pts=96, panels=8, M=64, nr=0)),
        ("48u,M48,nr60", dict(nu_pts=48, panels=1, M=48, nr=60)),
        ("48u,M64,nr60", dict(nu_pts=48, panels=1, M=64, nr=60)),
        ]
res = {}
for name, kw in runs:
    t0 = time.time(); sig, Hf = cf.closed_form(p, t, **kw); res[name] = (sig, Hf)
    print("%-28s  peak sig %.10e  peak Hf %.10e  (%.1fs)" % (name, np.max(np.abs(sig)), np.max(np.abs(Hf)), time.time() - t0), flush=True)
best = res["96u x8 panels,M32,exact"]
print("\nmax|X - best|/peak(best), best = 96u x 8 panels, M32, exact radial integral")
for name in res:
    s, H = res[name]
    print("%-28s  sig %.3e   Hf %.3e" % (name, np.max(np.abs(s - best[0])) / np.max(np.abs(best[0])), np.max(np.abs(H - best[1])) / np.max(np.abs(best[1]))))
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cf_refine.npz"), t=t, **{k.replace(' ', '_') + "_sig": v[0] for k, v in res.items()}, **{k.replace(' ', '_') + "_Hf": v[1] for k, v in res.items()})
