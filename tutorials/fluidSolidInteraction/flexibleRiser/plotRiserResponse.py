#!/usr/bin/env python3
"""Plot the response of the riser from the displacement of its axis.

    python3 plotRiserResponse.py [--start 130] [--end T] [--span 30] [case]

Reads postProcessing/*/solidPointDisplacementAlongLine_riserAxis.dat, written
by the riserAxis function object in system/controlDict, and writes three
figures in the case directory. They follow Figs. 7.24 to 7.26 of Jaiman and
Joshi (2021):

- riserSpectrumRms.png: (a) power spectrum of the in-line and cross-flow
  displacement, summed over the points of the riser axis and scaled to a
  maximum of 1, and (b) root mean square of the in-line and cross-flow
  displacement along the riser;
- riserEnvelope.png: the displacement of the riser axis minus its time
  average, one line per sample, (a) in-line and (b) cross-flow;
- riserSpaceTime.png: the same displacement against time and position along
  the riser, over the last --span time units of the samples used.

Only the samples from --start to --end are used. The coupling starts at
t = 100 and the response has settled by about t = 130. Lengths are in riser
diameters and time in D/U: the case has D = 1 and U = 1. A run continued from
a written time writes a new file in postProcessing/<startTime>; the samples of
the later file replace those of the earlier one from its first time on.

Needs numpy and matplotlib; skips with a message if either is missing.
"""
import argparse
import glob
import os
import re
import sys

try:
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
except ImportError as error:
    print("Skipping the plots: %s" % error)
    sys.exit(0)

FILE = "solidPointDisplacementAlongLine_riserAxis.dat"

# Colours: in-line and cross-flow, text and grid, and a diverging map with a
# grey middle for the space-time plots
INLINE, CROSS = "#257de0", "#f47230"
INLINE_DARK, CROSS_DARK = "#0f4f9c", "#a8430f"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
DIVERGING = LinearSegmentedColormap.from_list(
    "diverging",
    [(0.055, 0.29, 0.59), (0.42, 0.67, 0.95), (0.937, 0.937, 0.937),
     (0.96, 0.62, 0.42), (0.72, 0.20, 0.08)])

COMPONENTS = (
    (0, "In-line", "Dx", INLINE, INLINE_DARK),
    (1, "Cross-flow", "Dy", CROSS, CROSS_DARK))


def read(path):
    """Return the points and the rows of one file"""
    points, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                m = re.match(r"#\s+\d+\s+(\S+)\s+(\S+)\s+(\S+)\s*$", line)
                if m:
                    points.append([float(v) for v in m.groups()])
            elif line.strip():
                rows.append(line.split())
    n = 1 + 3*len(points)
    # A run that is still going may have written part of its last row
    rows = [[float(v) for v in r] for r in rows if len(r) == n]
    return np.array(points), np.array(rows).reshape(-1, n)


def load(case):
    """Return the times, the points and the displacements, of shape
    (times, points, 3), of all files in time order"""
    files = glob.glob(os.path.join(case, "postProcessing", "*", FILE))
    if not files:
        sys.exit("No postProcessing/*/%s in %s" % (FILE, case))
    files.sort(key=lambda p: float(os.path.basename(os.path.dirname(p))))

    points, t, d = None, np.zeros(0), None
    for path in files:
        p, rows = read(path)
        if points is None:
            points, d = p, np.zeros((0, len(p), 3))
        elif p.shape != points.shape or abs(p - points).max() > 1e-6:
            sys.exit("%s has other points than the files before it" % path)
        if len(rows) == 0:
            continue
        keep = t < rows[0, 0] - 1e-9
        t = np.concatenate([t[keep], rows[:, 0]])
        d = np.concatenate([d[keep], rows[:, 1:].reshape(len(rows), -1, 3)])
    return t, points, d


def uniform(t, d):
    """Resample on a constant time interval if the samples are not evenly
    spaced, for example after a change of executeInterval"""
    dt = np.diff(t)
    step = np.median(dt)
    if abs(dt - step).max() < 1e-6*step:
        return t, d, step
    print("The samples are not evenly spaced: interpolated linearly to an "
          "interval of %g" % step)
    tu = np.arange(t[0], t[-1] + 0.5*step, step)
    du = np.empty((len(tu),) + d.shape[1:])
    for i in range(d.shape[1]):
        for c in range(3):
            du[:, i, c] = np.interp(tu, t, d[:, i, c])
    return tu, du, step


def style(ax, title):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(color=GRID, lw=1)
    ax.set_axisbelow(True)
    ax.tick_params(length=4)
    ax.set_title(title, loc="left", fontsize=14, fontweight="bold",
                 color=INK, pad=10)


def figure(title, subtitle):
    fig = plt.figure(figsize=(12, 6.8), dpi=150, facecolor="white")
    fig.text(0.06, 0.955, title, fontsize=18, fontweight="bold", color=INK,
             va="center")
    fig.text(0.06, 0.912, subtitle, fontsize=11.5, color=INK2, va="center")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("case", nargs="?",
                        default=os.path.dirname(os.path.abspath(__file__)))
    parser.add_argument("--start", type=float, default=130.0,
                        help="first time used (default 130)")
    parser.add_argument("--end", type=float, default=float("inf"),
                        help="last time used (default: the last sample)")
    parser.add_argument("--span", type=float, default=30.0,
                        help="time units in the space-time plot (default 30)")
    args = parser.parse_args()

    plt.rcParams.update({
        "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 12, "axes.edgecolor": AXIS, "axes.linewidth": 1.0,
        "xtick.color": AXIS, "ytick.color": AXIS, "xtick.labelcolor": INK2,
        "ytick.labelcolor": INK2, "axes.labelcolor": INK2})

    t, points, d = load(args.case)
    use = (t >= args.start - 1e-9) & (t <= args.end + 1e-9)
    if use.sum() < 16:
        sys.exit("Only %d samples from t = %g to %g: too few to plot"
                 % (use.sum(), args.start, args.end))
    t, d, dt = uniform(t[use], d[use])

    # Position along the riser, from 0 at the first point to 1 at the last
    axis = points[-1] - points[0]
    zL = (points - points[0]) @ axis/(axis @ axis)

    # Displacement minus its time average
    f = d - d.mean(axis=0)
    rms = np.sqrt((f**2).mean(axis=0))
    window = "t U/D = %g to %g, %d samples every %g" % (t[0], t[-1], len(t), dt)
    print("Samples used: " + window)

    # Power spectra, summed over the points of the axis
    n = len(t)
    freq = np.fft.rfftfreq(n, dt)
    hann = np.hanning(n)[:, None]

    fig = figure("Riser response in uniform flow",
                 "From the displacement of the riser axis, " + window + ".")
    ax = fig.add_axes([0.07, 0.11, 0.40, 0.68])
    style(ax, "(a) Power spectrum")
    for c, name, _, colour, _ in COMPONENTS:
        power = (abs(np.fft.rfft(f[:, :, c]*hann, axis=0))**2).sum(axis=1)
        power /= power.max()
        peak = freq[power.argmax()]
        ax.plot(freq, power, color=colour, lw=2,
                label="%s, peak at %.3f" % (name, peak))
        print("%s: peak of the spectrum at f D/U = %.4f (resolution %.4f), "
              "largest rms %.4f D at z/L = %.2f"
              % (name, peak, freq[1], rms[:, c].max(), zL[rms[:, c].argmax()]))
    ax.set_xlim(0, 2)
    ax.set_ylim(0, 1.1)
    ax.set_xlabel("f D / U")
    ax.set_ylabel("Power, scaled to a maximum of 1")
    ax.legend(frameon=False, loc="upper right", labelcolor=INK2)

    ax = fig.add_axes([0.57, 0.11, 0.38, 0.68])
    style(ax, "(b) Root mean square of the displacement")
    for c, name, _, colour, _ in COMPONENTS:
        ax.plot(rms[:, c], zL, color=colour, lw=2, label=name)
    ax.set_xlim(0, None)
    ax.set_ylim(0, 1)
    ax.set_xlabel("rms / D")
    ax.set_ylabel("z / L")
    ax.legend(frameon=False, loc="upper right", labelcolor=INK2)
    fig.savefig(os.path.join(args.case, "riserSpectrumRms.png"))

    # Envelope: one line per sample, at most 400 of them
    stride = max(1, n//400)
    fig = figure("Riser response envelope",
                 "Displacement of the riser axis minus its time average, "
                 + window + ".")
    for k, (c, name, label, colour, dark) in enumerate(COMPONENTS):
        ax = fig.add_axes([0.07 + 0.49*k, 0.11, 0.40, 0.68])
        style(ax, "(%s) %s" % ("ab"[k], name))
        ax.plot(f[::stride, :, c].T, zL, color=colour, lw=0.8, alpha=0.45)
        ax.plot(f[:, :, c].min(axis=0), zL, color=dark, lw=1.4)
        ax.plot(f[:, :, c].max(axis=0), zL, color=dark, lw=1.4)
        limit = 1.15*abs(f[:, :, c]).max()
        ax.set_xlim(-limit, limit)
        ax.set_ylim(0, 1)
        ax.set_xlabel("(%s - mean %s) / D" % (label, label))
        ax.set_ylabel("z / L")
    fig.savefig(os.path.join(args.case, "riserEnvelope.png"))

    # Space-time plot of the last args.span time units
    last = t >= t[-1] - args.span - 1e-9
    fig = figure("Riser response along the span",
                 "Displacement of the riser axis minus its time average, "
                 "t U/D = %g to %g." % (t[last][0], t[-1]))
    for k, (c, name, label, _, _) in enumerate(COMPONENTS):
        ax = fig.add_axes([0.07 + 0.49*k, 0.11, 0.33, 0.68])
        style(ax, "(%s) %s" % ("ab"[k], name))
        ax.grid(False)
        limit = abs(f[last, :, c]).max()
        mesh = ax.pcolormesh(t[last], zL, f[last, :, c].T, cmap=DIVERGING,
                             vmin=-limit, vmax=limit, shading="gouraud",
                             rasterized=True)
        ax.set_xlabel("t U / D")
        ax.set_ylabel("z / L")
        bar = fig.colorbar(mesh, ax=ax, fraction=0.06, pad=0.03)
        bar.outline.set_edgecolor(AXIS)
        bar.set_label("(%s - mean %s) / D" % (label, label), color=INK2)
    fig.savefig(os.path.join(args.case, "riserSpaceTime.png"))

    print("Written riserSpectrumRms.png, riserEnvelope.png and "
          "riserSpaceTime.png in " + os.path.abspath(args.case))


if __name__ == "__main__":
    main()
