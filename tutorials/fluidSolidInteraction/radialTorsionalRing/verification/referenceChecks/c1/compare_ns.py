import sys, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
from compare import load, rel, OBS
pairs = [("Radau rtol1e-11: Ns=48 vs Ns=64 (Nf=32)", "radau_{m}_1e-11_orig_Ns48_Nf32.npz", "radau_{m}_1e-11_orig_Ns64_Nf32.npz"),
         ("fixed Radau IIA f64 h=dt/4: Ns=48 vs Ns=64", "fixed_{m}_f64_mp1_n4_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n4_Ns64_Nf32.npz"),
         ("fixed Radau IIA f64 h=dt/8: Ns=48 vs Ns=64", "fixed_{m}_f64_mp1_n8_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n8_Ns64_Nf32.npz"),
         ("fixed Radau IIA f64 h=dt/16: Ns=48 vs Ns=64", "fixed_{m}_f64_mp1_n16_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n16_Ns64_Nf32.npz"),
         ("fixed f64: Ns=48 h=dt/8 vs h=dt/16", "fixed_{m}_f64_mp1_n8_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n16_Ns48_Nf32.npz"),
         ("fixed f64: Ns=64 h=dt/8 vs h=dt/16", "fixed_{m}_f64_mp1_n8_Ns64_Nf32.npz", "fixed_{m}_f64_mp1_n16_Ns64_Nf32.npz"),
         ("Radau rtol1e-11 Ns=48 vs fixed h=dt/16 Ns=48", "radau_{m}_1e-11_orig_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n16_Ns48_Nf32.npz"),
         ("Radau rtol1e-11 Ns=64 vs fixed h=dt/16 Ns=64", "radau_{m}_1e-11_orig_Ns64_Nf32.npz", "fixed_{m}_f64_mp1_n16_Ns64_Nf32.npz"),
         ("x87 fixed h=dt/16: Ns=48 vs Ns=64", "fixed_{m}_ld_mp1_n16_Ns48_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns64_Nf32.npz"),
         ("x87 fixed h=dt/8: Ns=48 vs Ns=64", "fixed_{m}_ld_mp1_n8_Ns48_Nf32.npz", "fixed_{m}_ld_mp1_n8_Ns64_Nf32.npz"),
         ("x87: Ns=48 h=dt/8 vs dt/16", "fixed_{m}_ld_mp1_n8_Ns48_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns48_Nf32.npz"),
         ("x87: Ns=64 h=dt/8 vs dt/16", "fixed_{m}_ld_mp1_n8_Ns64_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns64_Nf32.npz"),
         ("ROUND-OFF Ns=48 h=dt/16: f64 vs x87", "fixed_{m}_f64_mp1_n16_Ns48_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns48_Nf32.npz"),
         ("ROUND-OFF Ns=64 h=dt/16: f64 vs x87", "fixed_{m}_f64_mp1_n16_Ns64_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns64_Nf32.npz"),
         ("ROUND-OFF Ns=64 h=dt/8: f64 vs x87", "fixed_{m}_f64_mp1_n8_Ns64_Nf32.npz", "fixed_{m}_ld_mp1_n8_Ns64_Nf32.npz"),
         ("Radau rtol1e-11 Ns=48 vs x87 fixed h=dt/16 Ns=48", "radau_{m}_1e-11_orig_Ns48_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns48_Nf32.npz"),
         ("Radau rtol1e-11 Ns=64 vs x87 fixed h=dt/16 Ns=64", "radau_{m}_1e-11_orig_Ns64_Nf32.npz", "fixed_{m}_ld_mp1_n16_Ns64_Nf32.npz"),
         ("Radau rtol1e-11 Ns=48 vs x87 fixed h=dt/8 Ns=48", "radau_{m}_1e-11_orig_Ns48_Nf32.npz", "fixed_{m}_ld_mp1_n8_Ns48_Nf32.npz"),
         ("Radau rtol1e-11 Ns=64 vs x87 fixed h=dt/8 Ns=64", "radau_{m}_1e-11_orig_Ns64_Nf32.npz", "fixed_{m}_ld_mp1_n8_Ns64_Nf32.npz"),
         ("fixed f64: Ns=48 h=dt/4 vs h=dt/8", "fixed_{m}_f64_mp1_n4_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n8_Ns48_Nf32.npz"),
         ("fixed f64: Ns=64 h=dt/4 vs h=dt/8", "fixed_{m}_f64_mp1_n4_Ns64_Nf32.npz", "fixed_{m}_f64_mp1_n8_Ns64_Nf32.npz"),
         ("Radau rtol1e-11 Ns=48 vs fixed h=dt/8 Ns=48", "radau_{m}_1e-11_orig_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n8_Ns48_Nf32.npz"),
         ("Radau rtol1e-11 Ns=64 vs fixed h=dt/8 Ns=64", "radau_{m}_1e-11_orig_Ns64_Nf32.npz", "fixed_{m}_f64_mp1_n8_Ns64_Nf32.npz"),
         ("Radau rtol1e-11 Ns=64 vs fixed h=dt/4 Ns=64", "radau_{m}_1e-11_orig_Ns64_Nf32.npz", "fixed_{m}_f64_mp1_n4_Ns64_Nf32.npz"),
         ("Radau rtol1e-11 Ns=48 vs fixed h=dt/4 Ns=48", "radau_{m}_1e-11_orig_Ns48_Nf32.npz", "fixed_{m}_f64_mp1_n4_Ns48_Nf32.npz"),
         ("discretisation: fixed Ns=20 (h=dt/8, x87) vs fixed Ns=64 (h=dt/8 or dt/4 f64)", "fixed_{m}_ld_mp1_n8.npz", "fixed_{m}_f64_mp1_n8_Ns64_Nf32.npz")]
hdr = "%-9s" % "member" + "".join("%10s" % k[:9] for k in OBS) + "%10s" % "max"
for title, fa, fb in pairs:
    print("\n" + title); print(hdr)
    for m in ("combined", "torsion"):
        a, b = load(fa.format(m=m)), load(fb.format(m=m))
        if a is None or b is None: print("%-9s (missing)" % m); continue
        r = rel(a, b)
        print("%-9s" % m + "".join("%10.2e" % x for x in r) + "%10.2e" % np.nanmax(r))
