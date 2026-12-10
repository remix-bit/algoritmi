reset

set term qt 1 size 500,400
set title "sor heat"

set autoscale xfixmin
set autoscale xfixmax
set autoscale yfixmin
set autoscale yfixmax

set pm3d map
set palette defined 

splot "sor_heat.dat" u 1:2:3

reset

set term qt 2 size 500,400
set title "gs heat"

set autoscale xfixmin
set autoscale xfixmax
set autoscale yfixmin
set autoscale yfixmax

set pm3d map
set palette defined 

splot "gs_heat.dat" u 1:2:3
