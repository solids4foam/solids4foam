# Plot the response of the riser from the displacement of its axis
#
#     gnuplot -c plotRiserResponse.gnuplot [start [end [span]]]
#
# Run it in the case directory. It reads
# postProcessing/*/solidPointDisplacementAlongLine_riserAxis.dat, written by
# the riserAxis function object in system/controlDict, and writes three
# figures, after Figs. 7.24 to 7.26 of Jaiman and Joshi (2021):
# - riserSpectrumRms.png: (a) power spectrum of the in-line and cross-flow
#   displacement, summed over the points of the riser axis and scaled to a
#   maximum of 1, and (b) root mean square of the in-line and cross-flow
#   displacement along the riser;
# - riserEnvelope.png: the displacement of the riser axis minus its time
#   average, one line per sample, (a) in-line and (b) cross-flow;
# - riserSpaceTime.png: the same displacement against time and position along
#   the riser, over the last span time units of the samples used.
#
# Only the samples from start (default 130) to end (default, or -: the last
# sample) are used, and span defaults to 30. The coupling starts at t = 100
# and the response has settled by about t = 130. Lengths are in riser
# diameters and time in D/U: the case has D = 1 and U = 1.
#
# A run continued from a written time writes a new file in
# postProcessing/<startTime>: the samples of the later file replace those of
# the earlier one from its first time on. The spectrum is a discrete Fourier
# sum at the sample times, with a Hann window, so it does not need evenly
# spaced samples.

start = (ARGC >= 1 ? real(ARG1) : 130)
end = ((ARGC >= 2 && ARG2 ne "-") ? real(ARG2) : 1e30)
span = (ARGC >= 3 ? real(ARG3) : 30)

name = "solidPointDisplacementAlongLine_riserAxis.dat"
files = system("ls -1d postProcessing/*/".name." 2>/dev/null | sort -t/ -k2,2g")
nf = words(files)
if (nf == 0) {
    print "No postProcessing/*/".name." in ".system("pwd")
    exit
}

# Points of the axis, from the header of the first file
points = "< awk '/^# [0-9]+ / {print $3, $4, $5}' ".word(files, 1)
np = 0
set table $junk
plot points u (np = np + 1, $1):(0) w table
unset table
array PX[np]
array PY[np]
array PZ[np]
i = 0
set table $junk
plot points u (i = i + 1, PX[i] = $1, PY[i] = $2, PZ[i] = $3):(0) w table
unset table

# Position along the riser, from 0 at the first point to 1 at the last
array ZL[np]
ax = PX[np] - PX[1]
ay = PY[np] - PY[1]
az = PZ[np] - PZ[1]
do for [i=1:np] {
    ZL[i] = ((PX[i] - PX[1])*ax + (PY[i] - PY[1])*ay + (PZ[i] - PZ[1])*az) \
        /(ax*ax + ay*ay + az*az)
}

# Rows with all columns: a run that is still going may have written part of
# its last row
ncol = 1 + 3*np

# First time of each file: a later file replaces the earlier ones from then on
array FIRST[nf + 1]
do for [j=1:nf] {
    s = system("awk '!/^#/ && NF > 0 {print $1; exit}' ".word(files, j))
    FIRST[j] = (strlen(s) ? real(s) : 1e30)
}
FIRST[nf + 1] = 1e30
keep(t, j) = (t >= start - 1e-9 && t <= end + 1e-9 && t < FIRST[j + 1] - 1e-9)

# Count the samples, then read the in-line (x) and cross-flow (y)
# displacement of every point: D[idx(k, i, c)], with c = 1 in-line and 2
# cross-flow
nt = 0
do for [j=1:nf] {
    set table $junk
    plot word(files, j) u \
        ((valid(ncol) && keep($1, j)) ? (nt = nt + 1, $1) : NaN):(0) w table
    unset table
}
if (nt < 16) {
    print sprintf("Only %d samples from t = %g to %s: too few to plot", \
        nt, start, end < 1e29 ? sprintf("%g", end) : "the last sample")
    exit
}

idx(k, i, c) = 2*np*(k - 1) + 2*(i - 1) + c
array T[nt]
array D[2*np*nt]
k = 0
do for [j=1:nf] {
    set table $junk
    plot word(files, j) u ((valid(ncol) && keep($1, j)) ? \
        (k = k + 1, T[k] = $1, \
        sum [i=1:np] (D[idx(k, i, 1)] = column(3*i - 1), \
        D[idx(k, i, 2)] = column(3*i), 0)) : NaN):(0) w table
    unset table
}

# Time average, root mean square, smallest and largest value of the
# displacement minus its time average, for each point and component
array M[2*np]
array RMS[2*np]
array FMIN[2*np]
array FMAX[2*np]
do for [i=1:np] {
    do for [c=1:2] {
        m = (sum [k=1:nt] D[idx(k, i, c)])/nt
        M[2*(i - 1) + c] = m
        RMS[2*(i - 1) + c] = sqrt((sum [k=1:nt] (D[idx(k, i, c)] - m)**2)/nt)
        lo = 1e30
        hi = -1e30
        do for [k=1:nt] {
            v = D[idx(k, i, c)] - m
            lo = (v < lo ? v : lo)
            hi = (v > hi ? v : hi)
        }
        FMIN[2*(i - 1) + c] = lo
        FMAX[2*(i - 1) + c] = hi
    }
}
F(k, i, c) = D[idx(k, i, c)] - M[2*(i - 1) + c]

# Largest rms of each component and where it is
array RMSMAX[2]
array ZRMSMAX[2]
array FLIM[2]
do for [c=1:2] {
    RMSMAX[c] = 0
    FLIM[c] = 0
    do for [i=1:np] {
        if (RMS[2*(i - 1) + c] > RMSMAX[c]) {
            RMSMAX[c] = RMS[2*(i - 1) + c]
            ZRMSMAX[c] = ZL[i]
        }
        a = abs(FMIN[2*(i - 1) + c])
        b = abs(FMAX[2*(i - 1) + c])
        FLIM[c] = (a > FLIM[c] ? a : FLIM[c])
        FLIM[c] = (b > FLIM[c] ? b : FLIM[c])
    }
}

# Power spectra up to f D/U = 2, summed over the points of the axis, at the
# frequency resolution of the samples
duration = T[nt] - T[1]
dt = duration/(nt - 1)
nfreq = int(2.0*duration*nt/(nt - 1)) + 1
array FREQ[nfreq]
array W[nt]
do for [k=1:nt] {
    W[k] = 0.5*(1 - cos(2*pi*(T[k] - T[1])/duration))
}
array POWER[2*nfreq]
array PEAK[2]
do for [c=1:2] {
    pmax = 0
    do for [q=1:nfreq] {
        FREQ[q] = (q - 1)/(nt*dt)
        w = 2*pi*FREQ[q]
        p = sum [i=1:np] ( \
            (sum [k=1:nt] W[k]*F(k, i, c)*cos(w*T[k]))**2 \
          + (sum [k=1:nt] W[k]*F(k, i, c)*sin(w*T[k]))**2)
        POWER[2*(q - 1) + c] = p
        if (p > pmax) {
            pmax = p
            PEAK[c] = FREQ[q]
        }
    }
    do for [q=1:nfreq] {
        POWER[2*(q - 1) + c] = POWER[2*(q - 1) + c]/pmax
    }
}

window = sprintf("t U/D = %g to %g, %d samples every %g", T[1], T[nt], nt, dt)
print "Samples used: ".window
array LABEL[2] = ["In-line", "Cross-flow"]
array SYMBOL[2] = ["Dx", "Dy"]
do for [c=1:2] {
    print sprintf("%s: peak of the spectrum at f D/U = %.4f (resolution " \
        ."%.4f), largest rms %.4f D at z/L = %.2f", LABEL[c], PEAK[c], \
        FREQ[2], RMSMAX[c], ZRMSMAX[c])
}

# Style: in-line and cross-flow colours, text and grid, and a diverging map
# with a grey middle for the space-time plots
array COLOUR[2] = ["#257de0", "#f47230"]
array DARK[2] = ["#0f4f9c", "#a8430f"]
array FAINT[2] = ["#8c257de0", "#8cf47230"]
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

set terminal pngcairo size 1800,1020 font "Helvetica,17" background "white"
set encoding utf8
set border 3 lc rgb AXIS lw 1.5
set tics nomirror out scale 0.8 textcolor rgb INK2
set grid lc rgb GRID lw 1.5
set key top right noautotitle textcolor rgb INK2 nobox
set xlabel textcolor rgb INK2
set ylabel textcolor rgb INK2

heading(title, subtitle) = sprintf( \
    "set label 1 \"%s\" at screen 0.06, 0.955 font \"Helvetica Bold,26\" " \
    ."textcolor rgb INK; " \
    ."set label 2 \"%s\" at screen 0.06, 0.912 font \"Helvetica,17\" " \
    ."textcolor rgb INK2", title, subtitle)
panel(title) = sprintf("set label 3 \"%s\" at graph 0, 1.07 " \
    ."font \"Helvetica Bold,21\" textcolor rgb INK", title)
margins(left, right) = sprintf("set lmargin at screen %g; " \
    ."set rmargin at screen %g; set bmargin at screen 0.11; " \
    ."set tmargin at screen 0.79", left, right)

# Spectrum and root mean square
set output "riserSpectrumRms.png"
set multiplot
eval heading("Riser response in uniform flow", \
    "From the displacement of the riser axis, ".window.".")
eval margins(0.07, 0.47)
eval panel("(a) Power spectrum")
set xrange [0:2]
set yrange [0:1.1]
set xlabel "f D / U"
set ylabel "Power, scaled to a maximum of 1"
plot for [c=1:2] [q=1:nfreq:1] '+' \
    u (FREQ[int($1)]):(POWER[2*(int($1) - 1) + c]) w l lw 3 \
    lc rgb COLOUR[c] t sprintf("%s, peak at %.3f", LABEL[c], PEAK[c])
unset label 1
unset label 2
eval margins(0.57, 0.95)
eval panel("(b) Root mean square of the displacement")
set xrange [0:*]
set yrange [0:1]
set xlabel "rms / D"
set ylabel "z / L"
plot for [c=1:2] [i=1:np:1] '+' \
    u (RMS[2*(int($1) - 1) + c]):(ZL[int($1)]) w l lw 3 \
    lc rgb COLOUR[c] t LABEL[c]
unset multiplot

# Envelope: one line per sample, at most 150 of them
stride = int((nt + 149)/150)
set output "riserEnvelope.png"
set multiplot
eval heading("Riser response envelope", \
    "Displacement of the riser axis minus its time average, ".window.".")
set yrange [0:1]
set ylabel "z / L"
do for [c=1:2] {
    eval margins(0.07 + 0.49*(c - 1), 0.47 + 0.49*(c - 1))
    eval panel(sprintf("(%s) %s", c == 1 ? "a" : "b", LABEL[c]))
    set xrange [-1.15*FLIM[c]:1.15*FLIM[c]]
    set xlabel sprintf("(%s - mean %s) / D", SYMBOL[c], SYMBOL[c])
    plot for [k=1:nt:stride] [i=1:np:1] '+' \
            u (F(k, int($1), c)):(ZL[int($1)]) w l lw 1.2 \
            lc rgb FAINT[c] notitle, \
        [i=1:np:1] '+' u (FMIN[2*(int($1) - 1) + c]):(ZL[int($1)]) \
            w l lw 2.2 lc rgb DARK[c] notitle, \
        [i=1:np:1] '+' u (FMAX[2*(int($1) - 1) + c]):(ZL[int($1)]) \
            w l lw 2.2 lc rgb DARK[c] notitle
    unset label 1
    unset label 2
}
unset multiplot

# Space-time plot of the last span time units
k1 = 1
do for [k=1:nt] {
    if (T[k] < T[nt] - span - 1e-9) {
        k1 = k + 1
    }
}
set output "riserSpaceTime.png"
set multiplot
eval heading("Riser response along the span", \
    sprintf("Displacement of the riser axis minus its time average, " \
    ."t U/D = %g to %g.", T[k1], T[nt]))
set view map
set pm3d map corners2color mean
unset grid
set palette defined (-1 "#0e4a96", -0.5 "#6babf2", 0 "#efefef", \
    0.5 "#f59e6b", 1 "#b83314")
set urange [k1:nt]
set vrange [1:np]
set samples nt - k1 + 1
set isosamples np
set xrange [T[k1]:T[nt]]
set yrange [0:1]
set xlabel "t U / D"
set ylabel "z / L"
set cbtics textcolor rgb INK2
do for [c=1:2] {
    left = 0.07 + 0.49*(c - 1)
    eval margins(left, left + 0.33)
    eval panel(sprintf("(%s) %s", c == 1 ? "a" : "b", LABEL[c]))
    set colorbox user origin screen left + 0.35, 0.11 size screen 0.015, 0.68
    set cbrange [-FLIM[c]:FLIM[c]]
    set cblabel sprintf("(%s - mean %s) / D", SYMBOL[c], SYMBOL[c]) \
        textcolor rgb INK2
    splot '++' u (T[int($1 + 0.5)]):(ZL[int($2 + 0.5)]) \
        :(F(int($1 + 0.5), int($2 + 0.5), c)) w pm3d notitle
    unset label 1
    unset label 2
}
unset multiplot
set output

print "Written riserSpectrumRms.png, riserEnvelope.png and " \
    ."riserSpaceTime.png in ".system("pwd")
