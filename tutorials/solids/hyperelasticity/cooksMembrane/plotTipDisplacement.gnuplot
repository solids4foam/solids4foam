#
# Vertical displacement of the reference point (48, 52) mm against the load
# increment, from this run, with the Abaqus CPE4H value on a mesh with the same
# number of cells (gnuplot -e "cells = N"; 576 by default), where there is one,
# and the mesh-converged deal.II Q2 value
#

reset
set term pngcairo dashed size 1024,768 font "Arial,16"
set output "tipDisplacement.png"

set grid
set key right bottom
set xlabel "Load increment"
set ylabel "Vertical displacement (mm)"

if (!exists("cells")) cells = 576
abaqusText = system(sprintf("awk '!/^#/ && $1 == %d {print $3}' reference/abaqus_tipDisplacement.dat", cells))
dealII = real(system("awk '!/^#/ {v = $3} END {print v}' reference/dealII_tipDisplacement.dat"))

set arrow from graph 0, first dealII to graph 1, first dealII nohead dt 2 lw 2 lc rgb "black"
set label sprintf("deal.II Q2, converged: %.2f mm", dealII) at graph 0.02, first dealII offset 0, -1.2

if (strlen(abaqusText) > 0) {
    abaqus = 1000*real(abaqusText)
    plot "postProcessing/0/solidPointDisplacement_pointDisp.dat" \
             using 1:(1000*$3) with linespoints lw 2 pt 7 ps 0.8 lc rgb "blue" \
             title sprintf("solids4foam (this run, %d cells)", cells), \
         "+" using (30):(abaqus) every ::0::0 with points pt 5 ps 2 lc rgb "red" \
             title sprintf("Abaqus CPE4H, %d cells", cells)
} else {
    plot "postProcessing/0/solidPointDisplacement_pointDisp.dat" \
             using 1:(1000*$3) with linespoints lw 2 pt 7 ps 0.8 lc rgb "blue" \
             title sprintf("solids4foam (this run, %d cells)", cells)
}
