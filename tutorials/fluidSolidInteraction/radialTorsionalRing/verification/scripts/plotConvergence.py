#!/usr/bin/env python3
"""Plot the mesh convergence written by convergence.py.

Usage: plotConvergence.py [WORK_DIR] [OUTPUT_PNG]
Reads WORK_DIR/convergence.json (default: ../work) and writes a figure of the
max-norm errors (0-2 s window) against the mesh spacing, one panel per drive
(default output: WORK_DIR/convergence.png). Needs matplotlib; skips with a
message if it is missing.
"""
import sys as _sys
_sys.dont_write_bytecode = True
import json
import os
import sys

PANELS = (
    ("torsion", ["alpha_B", "T_B", "sig_rt", "T_A", "H_f"]),
    ("combined", ["alpha_B", "T_B", "sig_rt", "T_A", "H_f", "u_B", "sig_rr"]),
    ("radial", ["u_B", "bdot", "sig_rr", "p_b"]),
)
LABELS = {
    "alpha_B": r"$\alpha_B$", "T_B": r"$T_B$", "sig_rt": r"$\sigma_{r\theta}$",
    "T_A": r"$T_A$", "H_f": r"$H_f$", "u_B": r"$u_B$", "sig_rr": r"$\sigma_{rr}$",
    "bdot": r"$\dot b$", "p_b": r"$p_b$",
}
NTHETA = (64, 128, 256)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    work = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "work")
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(work, "convergence.png")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Skipping the plot: matplotlib is not available")
        return 0
    with open(os.path.join(work, "convergence.json")) as fh:
        conv = json.load(fh)["convergence"]
    h = [1.0 / n for n in NTHETA]
    fig, axes = plt.subplots(1, len(PANELS), figsize=(12, 4), sharey=True)
    for ax, (config, qois) in zip(axes, PANELS):
        res = conv.get(config, {}).get("0-2", {})
        ax.set_title(config)
        ax.set_xlabel(r"$1/n_\theta$")
        if "status" in res or not res:
            ax.text(0.5, 0.5, "incomplete", transform=ax.transAxes, ha="center")
            continue
        for q in qois:
            if q in res:
                ax.loglog(h, res[q]["E"], "o-", label=LABELS.get(q, q))
        e0 = 2.0e-2
        ax.loglog(h, [e0*(x/h[0])**2 for x in h], "k--", lw=1, label="2nd order")
        ax.loglog(h, [e0*(x/h[0]) for x in h], "k:", lw=1, label="1st order")
        ax.grid(True, which="both", lw=0.3)
        ax.legend(fontsize=8)
    axes[0].set_ylabel("max-norm error / max|reference|, 0-2 s")
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    print("written", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
