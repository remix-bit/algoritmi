reset

set grid

plot "coup.dat" u 1:2 with l title "th1 RK"
replot "coup.dat" u 1:3 with l title "th2 RK"
replot "coup.dat" u 1:4 with l title "th1 Verlet"
replot "coup.dat" u 1:5 with l title "th2 Verlet"
