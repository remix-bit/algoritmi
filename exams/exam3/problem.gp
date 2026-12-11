reset

plot "problem.dat" i 0 u 1:2 w l title "RK4"
replot "problem.dat" i 1 u 1:2 w l title "FD"
