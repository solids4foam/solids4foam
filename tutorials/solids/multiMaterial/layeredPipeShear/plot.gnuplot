#!/usr/bin/gnuplot

set term pngcairo dashed font "Times,32" size 1920,1080

# Ratio of the Young's modulus of the outer material to that of the inner
# material: Allrun sets it with gnuplot -e "ratio=<value>"
if (!exists("ratio")) ratio = 10

# Geometry input
R1 = 0.05
R2 = 0.07
R3 = 0.1

# Material input
E1 = 20e9
E2 = ratio*E1
Nu1 = 0.35
Nu2 = 0.3
mu1 = E1/(2*(1 + Nu1))
mu2 = E2/(2*(1 + Nu2))

# Tangential traction on the outer surface: Allrun sets it from
# system/tangentialTractionDict with gnuplot -e "tau=<value>"
if (!exists("tau")) tau = 4.0e6

# Angle of the sampled line from the x axis
a = 45.375*pi/180

# Analytical solution of Nie and Batra: the shear stress does not depend on
# the materials, and the radial and the circumferential stresses are zero
sigmaRTheta(x) = tau*R3**2/x**2
uTheta1(x) = (x < R2) ? tau*R3**2/(2*mu1)*(x/R1**2 - 1/x) : 1/0
uTheta2(x) = (x >= R2) ? 0.5*tau*R3**2\
 * ((1/(mu1*R1**2) - 1/(mu1*R2**2) + 1/(mu2*R2**2))*x - 1/(mu2*x)) : 1/0

# Directory of the sampled line at the latest time: Allrun sets it with
# gnuplot -e "dir='<directory>'", as foam-extend writes the samples to
# postProcessing/sets and the other variants to postProcessing/sample
if (!exists("dir")) dir = "postProcessing/sample/1"
fileSigma = dir."/line_sigma:Transformed.xy"
fileD = dir."/line_D.xy"

set grid
set xrange [49:101]
set xtics 50, 10, 100
set xlabel "r [mm]" font "Times,38"
set key r t spacing 1.1
set datafile separator whitespace
set style line 1 linecolor rgb 'red' linetype 1 linewidth 2
set style line 2 linecolor rgb 'black' linetype 6 linewidth 2 ps 3
set samples 1000

# The material interface
set arrow 1 from first 1e3*R2, graph 0 to first 1e3*R2, graph 1 nohead dt 2\
    lc rgb 'gray50'

# Shear stress
set output 'sigmaRTheta.png'
set yrange [0:4.5]
set ytics 0.5
set ylabel "{/Symbol s}_{r{/Symbol q}} / {/Symbol t}" font "Times Bold,38"
plot sigmaRTheta(1e-3*x)/tau w l ls 1 title "Analytical",\
    fileSigma using (1e3*$1):($3/tau) w p ls 2\
    title "solids4foam"

# Circumferential displacement
set output 'uTheta.png'
set key l t
set yrange [0:*]
set ytics autofreq
set ylabel "u_{/Symbol q} [{/Symbol m}m]" font "Times Bold,38"
plot 1e6*uTheta1(1e-3*x) w l ls 1 title "Analytical",\
    1e6*uTheta2(1e-3*x) w l ls 1 notitle,\
    fileD using (1e3*$1):(1e6*(-$2*sin(a) + $3*cos(a))) w p ls 2\
    title "solids4foam"
