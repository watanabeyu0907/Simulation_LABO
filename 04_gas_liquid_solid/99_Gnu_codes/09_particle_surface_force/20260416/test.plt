set style line 100 lt 1 lw 48 ps 2 lc rgb 'blue' 

set xrange [-4:4]
set yrange [-1.5:1.5]
set xtics 1.0
set ytics 8.0



unset grid
set xlabel "x"
set ylabel "tanh(x)"
set title "Plot of tanh(x)"
f(x) = (x < 0) ? -1 : 1

plot tanh(x) with lines ls 100 title "tanh(x)"
pause -1