import sys, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from rtgen import OBS
def load(f):
    f = os.path.join(H, f)
    if not os.path.exists(f): return None
    d = np.load(f); O = d["O"]
    if "Olo" in d.files: O = d["Ohi"]   # obs rounded to float64 (lo part kept separately)
    return d["t"], O, (d["Olo"] if "Olo" in d.files else None)
def rel(a, b, sel=None):
    (ta, A, Alo), (tb, Bv, Blo) = a, b
    assert ta.size == tb.size and np.max(np.abs(ta - tb)) < 1e-12, (ta.size, tb.size)
    Dd = A - Bv
    if Alo is not None and Blo is not None: Dd = Dd + (Alo - Blo)
    pk = np.max(np.abs(Bv), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.max(np.abs(Dd), axis=0) / pk
pairs = [
 ("ROUND-OFF: fixed f64(40-digit mats) vs fixed x87(40-digit mats), h=dt/8", "fixed_{m}_f64_mp1_n8.npz", "fixed_{m}_ld_mp1_n8.npz"),
 ("ROUND-OFF: same, h=dt/4", "fixed_{m}_f64_mp1_n4.npz", "fixed_{m}_ld_mp1_n4.npz"),
 ("ROUND-OFF: same, h=dt/2", "fixed_{m}_f64_mp1_n2.npz", "fixed_{m}_ld_mp1_n2.npz"),
 ("MATRICES: fixed f64 numpy-built mats vs f64 40-digit mats, h=dt/8", "fixed_{m}_f64_mp0_n8.npz", "fixed_{m}_f64_mp1_n8.npz"),
 ("STEP: fixed x87 h=dt/4 vs h=dt/8", "fixed_{m}_ld_mp1_n4.npz", "fixed_{m}_ld_mp1_n8.npz"),
 ("STEP: fixed x87 h=dt/2 vs h=dt/8", "fixed_{m}_ld_mp1_n2.npz", "fixed_{m}_ld_mp1_n8.npz"),
 ("STEP: fixed f64 numpy mats h=dt/4 vs h=dt/8", "fixed_{m}_f64_mp0_n4.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("STEP: fixed f64 numpy mats h=dt vs h=dt/8", "fixed_{m}_f64_mp0_n1.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau rtol1e-11 (make_reference settings) vs fixed f64 numpy mats h=dt/8", "radau_{m}_1e-11_orig.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau rtol1e-12 (atol orig) vs fixed h=dt/8", "radau_{m}_1e-12_orig.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau rtol1e-13 (atol orig) vs fixed h=dt/8", "radau_{m}_1e-13_orig.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau rtol1e-11 (atol tight) vs fixed h=dt/8", "radau_{m}_1e-11_tight.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau rtol1e-12 (atol tight) vs fixed h=dt/8", "radau_{m}_1e-12_tight.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau rtol1e-13 (atol tight) vs fixed h=dt/8", "radau_{m}_1e-13_tight.npz", "fixed_{m}_f64_mp0_n8.npz"),
 ("ADAPTIVE: Radau 1e-11 vs Radau 1e-12 (atol orig)", "radau_{m}_1e-11_orig.npz", "radau_{m}_1e-12_orig.npz"),
 ("ADAPTIVE: Radau 1e-12 vs Radau 1e-13 (atol orig)", "radau_{m}_1e-12_orig.npz", "radau_{m}_1e-13_orig.npz"),
]
hdr = "%-9s" % "member" + "".join("%10s" % k[:9] for k in OBS) + "%10s%10s" % ("max", "max-T_A")
for title, fa, fb in pairs:
    print("\n" + title + "   [max_t|diff| / max_t|q|]"); print(hdr)
    for m in ("torsion", "combined", "radial"):
        a, b = load(fa.format(m=m)), load(fb.format(m=m))
        if a is None or b is None: print("%-9s (missing)" % m); continue
        r = rel(a, b); ok = np.isfinite(r)
        noA = [r[i] for i, k in enumerate(OBS) if k != "T_A" and np.isfinite(r[i])]
        print("%-9s" % m + "".join("%10.2e" % x for x in r) + "%10.2e%10.2e" % (np.max(r[ok]), max(noA)))
