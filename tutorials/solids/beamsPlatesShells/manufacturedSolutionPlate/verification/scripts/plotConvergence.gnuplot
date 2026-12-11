# Plot the relative L2 errors of w and M against the mesh spacing for one
# mesh variant, with first- and second-order guide slopes.
#
# Invoked by the verification driver as:
#   gnuplot -e "profiles='...'; variant='hex'; output='...'"
#           plotConvergence.gnuplot

set terminal pdfcairo dashed enhanced size 5in,3.5in
set output output

data = sprintf("%s/%s_errors.txt", profiles, variant)

set grid
set logscale xy
set format x "%.3g"
set format y "%g"
set xlabel "Mesh spacing (m)"
set ylabel "Relative L2 error"
set title sprintf("%s mesh", variant)
set key inside right bottom opaque box

# Anchor the guide slopes on the coarsest point and keep the axes on the data
stats data using 1:2 nooutput
coarse_h = STATS_max_x
coarse_e = STATS_max_y
fine_h = STATS_min_x
fine_e = STATS_min_y
stats data using 3 nooutput
fine_e = (STATS_min < fine_e) ? STATS_min : fine_e
coarse_e = (STATS_max > coarse_e) ? STATS_max : coarse_e

set xrange [fine_h/1.6:coarse_h*1.6]
set yrange [fine_e/3:coarse_e*2]
set xtics (coarse_h, coarse_h/2, coarse_h/4, coarse_h/8)

plot data using 1:2 with linespoints pt 6 ps 0.8 lc rgb "#d7191c" \
         title "L2 error of w", \
     data using 1:3 with linespoints pt 8 ps 0.8 lc rgb "#2c7bb6" \
         title "L2 error of M", \
     coarse_e*(x/coarse_h)**1 with lines dt 2 lc rgb "#777777" \
         title "1st order", \
     coarse_e*(x/coarse_h)**2 with lines dt 3 lc rgb "#777777" \
         title "2nd order"
