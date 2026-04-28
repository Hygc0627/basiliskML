set terminal pngcairo size 1800,1800 enhanced font ",14"
set output "capwave-pressure-snapshots.png"

set multiplot layout 4,2 rowsfirst margins 0.06,0.98,0.05,0.98 spacing 0.04,0.05
set size ratio -1
set xrange [0:2]
set yrange [-1:1]
set cblabel "|u|"
set palette rgb 33,13,10
set cbrange [0:0.08]
unset key
set view map
unset colorbox

set title "Unsplit, t = 0"
plot "test/splitTest/capwave/unsplit-snapshot-0.000.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/unsplit-interface-0.000.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = 0"
plot "test/splitTest/capwave/split-snapshot-0.000.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/split-interface-0.000.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, t = T/4"
plot "test/splitTest/capwave/unsplit-snapshot-0.141.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/unsplit-interface-0.141.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = T/4"
plot "test/splitTest/capwave/split-snapshot-0.141.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/split-interface-0.141.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, t = T/2"
plot "test/splitTest/capwave/unsplit-snapshot-0.282.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/unsplit-interface-0.282.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = T/2"
plot "test/splitTest/capwave/split-snapshot-0.282.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/split-interface-0.282.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, t = T"
plot "test/splitTest/capwave/unsplit-snapshot-0.564.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/unsplit-interface-0.564.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, t = T"
plot "test/splitTest/capwave/split-snapshot-0.564.dat" u 1:2:4 w image, \
     "test/splitTest/capwave/split-interface-0.564.dat" u 1:2 w l lc rgb "white" lw 1.5

unset multiplot

reset
set terminal pngcairo size 1400,900 enhanced font ",16"
set output "capwave-pressure-amplitude.png"
set grid
set key top right
set xrange [0:25]
set yrange [0:1.05]
set xlabel "{/Symbol t} = {/Symbol w}_0 t"
set ylabel "normalized crest amplitude"
plot "test/splitTest/capwave/unsplit-amplitude.dat" u 2:($3/0.01) w l lw 3 lc rgb "#1f77b4" t "Unsplit", \
     "test/splitTest/capwave/split-amplitude.dat" u 2:($3/0.01) w l lw 3 lc rgb "#d62728" t "Split"
