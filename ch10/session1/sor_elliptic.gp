reset

set autoscale xfixmin
set autoscale xfixmax
set autoscale yfixmin
set autoscale yfixmax

set pm3d map
set palette defined 

splot "sor_elliptic.dat" u 1:2:3
