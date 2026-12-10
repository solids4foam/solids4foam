#!/usr/bin/env python3
"""QoI extraction, reference errors and conservation diagnostics
for one radialTorsionalRing case (portable: uses only the case directory).

Usage: analyse_case.py CASE_DIR        (writes CASE_DIR/analysis.json and CASE_DIR/series.csv)

Inputs (case dir): rtDiagFluid.dat, rtDiagSolid.dat, reference.json.
All extensive quantities are converted to per radian, per unit depth (divide by 2 pi dz).
Errors: E = max_t |num - ref| / max_t |ref| over t > 2 dt (max-norm, the convention of
convergence.py), over the time levels reached; "complete" is false, and a warning is
printed, if the run stops before the end time of its reference. Conservation-balance
residuals are also reported per time window; a window the run does not reach to its end
is reported as incomplete.

Derived balances (all from the CFD's own data):
  fluid AM:     T_bal = -dH_f/dt + T_c - F_c            (torque of the fluid on the wall)
  solid AM:     T_A,num = dH_s/dt - T_wall              (drive torque applied at R = A)
  fluid energy: res_Ef = dKE_f/dt + P_wall - P_c + D_f  (P_wall = power fluid -> solid)
  solid energy: P_A,num = d(KE_s + W_s)/dt - P_wall      (drive power at R = A)
"""
import sys as _sys
_sys.dont_write_bytecode = True
import json
import math
import os
import sys

import numpy as np


WINDOWS = [(0, 0.5), (0.5, 1.0), (1.0, 1.5), (1.5, 1.8), (1.8, 2.0), (0, 2.0)]


def load(C, dz=0.1):
    """Diagnostics and reference of case C on the solver time levels.

    The fluid and solid histories must hold the same time levels. A run that
    stops between the two function objects of its last time step leaves one
    extra row in one file; that row is dropped. Any other mismatch, a time
    level outside the reference, non-finite values or unordered times raise
    ValueError, as np.interp would otherwise hold the reference constant.
    """
    F = np.loadtxt(os.path.join(C, "rtDiagFluid.dat"), ndmin=2)
    S = np.loadtxt(os.path.join(C, "rtDiagSolid.dat"), ndmin=2)
    if abs(len(F) - len(S)) > 1:
        raise ValueError(
            f"{C}: rtDiagFluid.dat has {len(F)} rows and rtDiagSolid.dat "
            f"{len(S)}; the histories do not match")
    n = min(len(F), len(S))
    F, S = F[:n], S[:n]
    t = F[:, 0]
    if n < 3 or not np.all(np.isfinite(F)) or not np.all(np.isfinite(S)) or np.any(np.diff(t) <= 0):
        raise ValueError(f"{C}: fewer than 3 time levels, non-finite values or unordered times")
    if not np.allclose(t, S[:, 0], rtol=0, atol=1e-9):
        raise ValueError(f"{C}: the fluid and solid diagnostics are at different times")
    ref = json.load(open(os.path.join(C, "reference.json")))
    tr = np.array(ref["t"])
    if t[0] < tr[0] - 1e-9 or t[-1] > tr[-1] + 1e-9:
        raise ValueError(
            f"{C}: the run (t = {t[0]:g}..{t[-1]:g}) is not inside the reference "
            f"(t = {tr[0]:g}..{tr[-1]:g})")
    k2 = 2 * math.pi * dz
    R = {k: np.interp(t, tr, np.array(ref[k])) for k in ref if isinstance(ref[k], list) and len(ref[k]) == len(tr)}
    N = ref["args"]["ntheta"]
    cpol = math.cos(math.pi / N)
    num = dict(
        u_B=S[:, 2], alpha_B=S[:, 3], alpha_A=S[:, 9], u_A=S[:, 8], n2_amp=np.hypot(S[:, 4], S[:, 5]),
        bdot=F[:, 17] / cpol, w_wall=F[:, 16] / cpol,
        p_b=F[:, 3], sig_nv=F[:, 5], sig_rr=F[:, 4], sig_rt=F[:, 6], T_B=F[:, 7] / k2, Q=F[:, 14] / k2,
        H_f=F[:, 9] / k2, KE_f=F[:, 10] / k2, D_f=F[:, 11] / k2, P_wall=F[:, 8] / k2, P_c=F[:, 15] / k2,
        F_c=F[:, 12] / k2, T_c=F[:, 13] / k2,
        H_s=S[:, 13] / k2, KE_s=S[:, 14] / k2, W_s=S[:, 15] / k2, lmin=S[:, 16], Jmin=S[:, 17], Jmax=S[:, 18])
    d = lambda x: np.gradient(x, t, edge_order=2)  # noqa: E731
    num["T_bal"] = -d(num["H_f"]) + num["T_c"] - num["F_c"]
    num["T_A"] = d(num["H_s"]) - num["T_B"]
    num["P_A"] = d(num["KE_s"] + num["W_s"]) - num["P_wall"]
    num["res_Ef"] = d(num["KE_f"]) + num["P_wall"] - num["P_c"] + num["D_f"]
    refq = dict(
        u_B=R["u_Rf"], alpha_B=R["alpha_Rf"], alpha_A=R["alpha_A"], u_A=0 * t, n2_amp=0 * t,
        bdot=R["bdot"], w_wall=R["b"] * R["omega_B"],
        p_b=R["p_b"], sig_nv=R["sig_nv_b"], sig_rr=R["sig_rr_b"], sig_rt=R["sig_rt_b"], T_B=R["T_B"], Q=R["Q"],
        H_f=R["H_f"], KE_f=R["KE_f"], D_f=R["D_f"], P_wall=R["sig_rr_b"] * R["b"] * R["bdot"] + R["T_B"] * R["omega_B"],
        P_c=R["P_c_in"], F_c=R["H_flux_out"], T_c=0 * t, H_s=R["H_s"], KE_s=R["KE_s"], W_s=R["V_s"],
        T_bal=R["T_B"], T_A=R["T_A"], P_A=R["P_A"], res_Ef=0 * t)
    return t, num, refq, ref


def main():
    C = sys.argv[1]
    t, num, refq, ref = load(C)
    dt0 = float(t[1] - t[0])
    t_end = float(ref["args"]["tend"])
    complete = bool(t[-1] + 0.5 * dt0 >= t_end)
    out = {"case": os.path.basename(os.path.abspath(C)), "args": ref["args"], "t_end_reached": float(t[-1]),
           "t_end_expected": t_end, "complete": complete,
           "error_window": [2 * dt0, float(t[-1])]}
    if not complete:
        print(f"WARNING: the run ends at t = {t[-1]:g}, before t = {t_end:g}; "
              "the errors cover only the time levels reached", file=sys.stderr)
    sel = t > 2 * dt0
    for k in num:
        if k not in refq:
            continue
        sc = float(np.max(np.abs(refq[k][sel])))
        e = float(np.max(np.abs(num[k][sel] - refq[k][sel])))
        out[k] = dict(max_abs_err=e, max_ref=sc, rel=e / sc if sc > 0 else None, max_num=float(np.max(np.abs(num[k][sel]))))
    # normal traction decomposition relative to max |sigma_rr|
    srr = out["sig_rr"]["max_ref"]
    out["normal_decomposition_rel_srr"] = dict(
        pressure=out["p_b"]["max_abs_err"] / srr, viscous=out["sig_nv"]["max_abs_err"] / srr,
        total=out["sig_rr"]["max_abs_err"] / srr)
    nvr = np.abs(refq["sig_nv"]) > 0.2 * np.max(np.abs(refq["sig_nv"])) if np.max(np.abs(refq["sig_nv"])) > 0 else None
    if nvr is not None and nvr.any():
        out["nv_fraction_median"] = float(np.median(num["sig_nv"][nvr] / refq["sig_nv"][nvr]))
    Tsc = out["T_B"]["max_ref"]
    if Tsc > 0:
        out["wall_torque_vs_AM_balance_rel"] = float(np.max(np.abs(num["T_B"][sel] - num["T_bal"][sel])) / Tsc)
    E = np.max(np.abs(refq["KE_f"])) + np.max(np.abs(refq["KE_s"])) + np.max(np.abs(refq["W_s"]))
    out["fluid_energy_residual_max_rel_to_power"] = float(np.max(np.abs(num["res_Ef"][sel])) / max(np.max(np.abs(refq["P_wall"])), 1e-300))
    out["notes"] = {"torque_units": "T_B, T_A, T_c, H_f, H_s are per radian and per metre of depth (rtDiag value / (2 pi dz)); multiply by 2 pi for the whole annulus per metre of depth"}
    # momentum / energy balance windows (relative to the reference torque / interface power in the window);
    # a window that the run does not reach to its end is marked incomplete
    win = {}
    for a, b in WINDOWS:
        if t[-1] + 0.5 * dt0 < b:
            win[f"{a:g}-{b:g}"] = {"status": f"not covered: the run ends at t = {t[-1]:g}"}
            continue
        s_ = (t > max(a, 2 * dt0) + 1e-9) & (t <= b + 1e-9)
        if not s_.any():
            win[f"{a:g}-{b:g}"] = {"status": "no time levels in the window"}
            continue
        Ts = float(np.max(np.abs(refq["T_B"][s_])))
        Ps = float(np.max(np.abs(refq["P_wall"][s_])))
        win[f"{a:g}-{b:g}"] = dict(
            AM_balance_rel_T=float(np.max(np.abs(num["T_B"][s_] - num["T_bal"][s_])) / Ts) if Ts > 0 else None,
            fluid_energy_residual_rel_P=float(np.max(np.abs(num["res_Ef"][s_])) / Ps) if Ps > 0 else None,
            solid_energy_residual_rel_P=float(np.max(np.abs(num["P_A"][s_] - refq["P_A"][s_])) / Ps) if Ps > 0 else None)
    out["balance_windows"] = win
    Psc = float(np.max(np.abs(refq["P_wall"][sel])))
    out["solid_energy_residual_rel_to_max_interface_power"] = float(np.max(np.abs(num["P_A"][sel] - refq["P_A"][sel])) / Psc)
    out["fluid_energy_residual_rel_to_max_interface_power"] = float(np.max(np.abs(num["res_Ef"][sel])) / Psc)
    out["min_principal_stretch"] = float(np.min(num["lmin"]))
    out["J_range"] = [float(np.min(num["Jmin"])), float(np.max(num["Jmax"]))]
    out["n2_amp_max"] = float(np.max(num["n2_amp"]))
    out["n2_amp_series_0p1s"] = [[float(x), float(y)] for x, y in zip(t[::40], num["n2_amp"][::40])]
    with open(os.path.join(C, "analysis.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    keys = list(num)
    with open(os.path.join(C, "series.csv"), "w") as fh:
        fh.write("t," + ",".join(f"num_{k},ref_{k}" for k in keys) + "\n")
        for i in range(t.size):
            fh.write(f"{t[i]:.6g}," + ",".join(f"{num[k][i]:.9e},{(refq[k][i] if k in refq else float('nan')):.9e}" for k in keys) + "\n")
    short = {k: (round(v["rel"], 6) if isinstance(v, dict) and v.get("rel") is not None else v)
             for k, v in out.items() if k not in ("args", "n2_amp_series_0p1s")}
    print(json.dumps(short, indent=1, default=str))


if __name__ == "__main__":
    main()
