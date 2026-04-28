set terminal pngcairo size 1800,1800 enhanced font ",14"
set output "gravity-pressure-snapshots.png"

set multiplot layout 4,2 rowsfirst margins 0.06,0.98,0.05,0.98 spacing 0.04,0.05
set size ratio -1
set xrange [0:2]
set yrange [-1:1]
set cblabel "|u|"
set palette rgb 33,13,10
set cbrange [0:0.14]
unset key
set view map
unset colorbox

set title "Unsplit, t = 0"
plot "test/splitTest/gravity/unsplit-snapshot-0.000.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/unsplit-interface-0.000.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = 0"
plot "test/splitTest/gravity/split-snapshot-0.000.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/split-interface-0.000.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, t = T/4"
plot "test/splitTest/gravity/unsplit-snapshot-0.098.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/unsplit-interface-0.098.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = T/4"
plot "test/splitTest/gravity/split-snapshot-0.098.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/split-interface-0.098.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, t = T/2"
plot "test/splitTest/gravity/unsplit-snapshot-0.196.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/unsplit-interface-0.196.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = T/2"
plot "test/splitTest/gravity/split-snapshot-0.196.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/split-interface-0.196.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, t = T"
plot "test/splitTest/gravity/unsplit-snapshot-0.392.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/unsplit-interface-0.392.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = T"
plot "test/splitTest/gravity/split-snapshot-0.392.dat" u 1:2:4 w image, \
     "test/splitTest/gravity/split-interface-0.392.dat" u 1:2 w l lc rgb "white" lw 1.5

unset multiplot

set terminal pngcairo size 1400,900 enhanced font ",16"
set output "gravity-pressure-amplitude.png"
reset
set terminal pngcairo size 1400,900 enhanced font ",16"
set output "gravity-pressure-amplitude.png"
set grid
set key top right
unset title
set xrange [0:27]
set yrange [0:1.05]
set xlabel "{/Symbol t} = {/Symbol w}_0 t"
set ylabel "normalized crest amplitude"
plot "test/splitTest/gravity/unsplit-amplitude.dat" u 2:($3/0.00997592) w l lw 3 lc rgb "#1f77b4" t "Unsplit", \
     "test/splitTest/gravity/split-amplitude.dat" u 2:($3/0.00997592) w l lw 3 lc rgb "#d62728" t "Split"
