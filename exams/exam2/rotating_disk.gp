reset

set key top right
set dummy r

set term qt 1 size 500,400

set title "N = 40"

plot   "rotating_disk.dat" i 0 u 1:2  title "vphi(r)" with lp
replot "rotating_disk.dat" i 0 u 1:3  title "g(r)"    with lp
replot "rotating_disk.dat" i 0 u 1:4  title "p(r)"    with lp

set term qt 2 size 800,600

set title font ",18"
set title "N = 160"

plot   "rotating_disk.dat" i 2 u 1:2  title "vphi(r)" with lp
replot "rotating_disk.dat" i 2 u 1:3  title "g(r)"    with lp
replot "rotating_disk.dat" i 2 u 1:4  title "p(r)"    with lp

set term qt 3 size 500,400

set title "N = 5120"

plot   "rotating_disk.dat" i 7 u 1:2  title "vphi(r)" with l
replot "rotating_disk.dat" i 7 u 1:3  title "g(r)"    with l
replot "rotating_disk.dat" i 7 u 1:4  title "p(r)"    with l
