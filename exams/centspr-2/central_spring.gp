reset 
# Set column indices 
ix  = 2 
iy  = 3 

# Set plot specifications 
set grid 
set key    font ",14" 
set title  font ",14" 
set tics   font ",14" 
set xlabel "x"  font ",14" 
set ylabel "y"  font ",14" 

# Plot  
filename = "central_spring.dat" 
plot   filename using ix:iy  index 0 title "RK4"   with lines   
replot filename using ix:iy  index 1 title "PV"   with lines 
