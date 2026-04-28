set terminal pngcairo size 1500,950 enhanced font 'DejaVu Sans,18'
set output '/home/user/basilisk/src/test/raw_residual_5ml_then_icpcg_step1.png'
set title 'Step 1 pressure Poisson convergence, 192x192 capwave'
set xlabel 'Iteration count'
set ylabel 'Raw residual ||Ax-b||_2'
set logscale y
set grid xtics ytics mxtics mytics
set key top right
set format y '10^{%T}'
set style line 1 lc rgb '#6b7280' lw 2 pt 9 ps 0.55
set style line 2 lc rgb '#0f766e' lw 3
set style line 3 lc rgb '#f97316' pt 7 ps 1.25
set style line 4 lc rgb '#0f766e' pt 9 ps 0.55
set style line 5 lc rgb '#111827' dt 2 lw 2
plot \
 '/home/user/basilisk/src/test/plot_5ml_baseline.dat' using 1:2 with linespoints ls 1 title 'pure ICPCG', \
 '/home/user/basilisk/src/test/plot_5ml_line.dat' using 1:2 with lines ls 2 title '5 ML directions + ICPCG', \
 '/home/user/basilisk/src/test/plot_5ml_ml.dat' using 1:2 with points ls 3 title 'ML direction steps', \
 '/home/user/basilisk/src/test/plot_5ml_icpcg.dat' using 1:2 with points ls 4 title 'ICPCG steps after ML', \
 1e-6 with lines ls 5 title 'raw residual 1e-6'
