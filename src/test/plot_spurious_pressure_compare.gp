set terminal pngcairo size 1800,1800 enhanced font ",14"
set output "spurious-pressure-snapshots.png"

set multiplot layout 4,2 rowsfirst margins 0.06,0.98,0.05,0.98 spacing 0.04,0.05
set size ratio -1
set xrange [-0.5:0.5]
set yrange [-0.5:0.5]
set cblabel "|u|"
set palette rgb 33,13,10
set cbrange [0:1.5e-6]
unset key
set view map
unset colorbox

set title "Unsplit, {/Symbol t}=0"
plot "test/splitTest/spurious/unsplit-snapshot-0.00.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/unsplit-interface-0.00.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, {/Symbol t}=0"
plot "test/splitTest/spurious/split-snapshot-0.00.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/split-interface-0.00.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, {/Symbol t}=0.25"
plot "test/splitTest/spurious/unsplit-snapshot-0.25.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/unsplit-interface-0.25.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, {/Symbol t}=0.25"
plot "test/splitTest/spurious/split-snapshot-0.25.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/split-interface-0.25.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, {/Symbol t}=0.5"
plot "test/splitTest/spurious/unsplit-snapshot-0.50.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/unsplit-interface-0.50.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, {/Symbol t}=0.5"
plot "test/splitTest/spurious/split-snapshot-0.50.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/split-interface-0.50.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Unsplit, {/Symbol t}=1"
plot "test/splitTest/spurious/unsplit-snapshot-1.00.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/unsplit-interface-1.00.dat" u 1:2 w l lc rgb "white" lw 1.5

set title "Split, {/Symbol t}=1"
plot "test/splitTest/spurious/split-snapshot-1.00.dat" u 1:2:4 w image, \
     "test/splitTest/spurious/split-interface-1.00.dat" u 1:2 w l lc rgb "white" lw 1.5

unset multiplot

reset
set terminal pngcairo size 1400,900 enhanced font ",16"
set output "spurious-pressure-umax.png"
set logscale y
set grid
set key top right
set xrange [0:1]
set xlabel "{/Symbol t} = {/Symbol m} t / D^2"
set ylabel "max |u|"
plot "test/splitTest/spurious/unsplit-umax.dat" u 1:2 w l lw 3 lc rgb "#1f77b4" t "Unsplit", \
     "test/splitTest/spurious/split-umax.dat" u 1:2 w l lw 3 lc rgb "#d62728" t "Split"
