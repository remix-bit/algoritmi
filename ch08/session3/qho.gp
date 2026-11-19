reset

set term qt 1 size 500,400
set title "for/back integration in [-10, 10]"
set log y

plot "qho.dat" index 0 u 1:2 with l title "forward"
replot "qho.dat" index 1 u 1:2 with l title "backward"
replot exp(- x * x * 0.5) title "ground state" dt (40,40)

reset 

set term qt 2 size 500,400
set title "residual at midpoint against E"

plot "qho.dat" index 2 u 1:2 with l title "residual"
