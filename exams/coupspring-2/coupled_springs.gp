reset

ix = 2
iy = 3
iR = 4

set grid
set key font ",14"
set title font ",14"
set tics font ",14"

set term qt 1 size 500,400

plot   "coupled_spring.dat" i 0 using 1:ix   title "x"  w lines
replot "coupled_spring.dat" i 0 using 1:iy   title "y"  w lines
replot "coupled_spring.dat" i 0 using 1:iR   title "R"  w lines

set term qt 2 size 500,400

plot   "coupled_spring.dat" i 1 using 1:ix   title "x"  w lines
replot "coupled_spring.dat" i 1 using 1:iy   title "y"  w lines
replot "coupled_spring.dat" i 1 using 1:iR   title "R"  w lines

