reset

set grid

plot "wave.dat" index 0 using 1:2 title "k=1" with l
replot "wave.dat" index 1 using 1:2 title "k=2" with l
replot "wave.dat" index 2 using 1:2 title "k=3" with l
replot "wave.dat" index 3 using 1:2 title "k=4" with l
replot "wave.dat" index 4 using 1:2 title "k=5" with l
