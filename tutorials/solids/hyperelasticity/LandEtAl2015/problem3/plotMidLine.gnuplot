# The undeformed and deformed mid-wall lines of problem 3 of Land et al.
# (2015) in the x-z plane, in mm, from the sampled final displacement; the
# deformed apices are passed from Allrun as endoZ and epiZ
set terminal pngcairo size 640,720
set output "midLine.png"
set xlabel "x (mm)"
set ylabel "z (mm)"
set size ratio -1
set grid
set key top left
file = system("ls postProcessing/sampleMidLine/*/midLine_D.xy | tail -1")
plot file u (1e3*$1):(1e3*$3) w l lw 2 dt 2 lc rgb "gray" t "undeformed mid-wall", \
     file u (1e3*($1 + $4)):(1e3*($3 + $6)) w l lw 2 lc rgb "blue" t "deformed mid-wall", \
     "+" u (0):(endoZ) every ::0::0 w p pt 7 ps 1.2 lc rgb "red" t "deformed endocardial apex", \
     "+" u (0):(epiZ) every ::0::0 w p pt 5 ps 1.2 lc rgb "dark-green" t "deformed epicardial apex"
