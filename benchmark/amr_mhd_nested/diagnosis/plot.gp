# Run with gnuplot after split.py generates fields.csv and rates.csv.
set terminal pngcairo size 1800,760 enhanced font "DejaVu Sans,18"
set output "convergence.png"
set datafile separator ","
set datafile columnheaders
set multiplot layout 1,2 margins 0.09,0.98,0.15,0.88 spacing 0.10,0
set border 3 lc rgb "#708597"
set grid ytics lw 1 lc rgb "#d9e2ea"
set logscale x 2
set xrange [7.25:284]
set xtics (8,16,32,64,128,256)
set tics out nomirror scale 0.5
set xlabel "Base cells per direction" offset 0,-0.5
set ylabel "Order from preceding width"
set title "Measured magnetic convergence order" offset 0,1 font ",20"
set key bottom right opaque samplen 1.5 spacing 1.4
set yrange [2.65:3.04]
set ytics 0.05
blue="#1e4e89"
teal="#007770"
red="#c44723"
navy="#152c42"
plot 3 lc rgb navy lw 2 dt 2 notitle, \
  "rates.csv" using (strcol(1) eq "strip" && strcol(4) eq "hlld" && strcol(5) eq "cfl" && $6==1 ? $8 : 1/0):9 w lp pt 7 ps 1.2 lw 3 lc rgb blue title "Uniform", \
  "" using ($2==1 && $3==0 && $6==1 ? $8 : 1/0):9 w p pt 4 ps 2.4 lw 3 lc rgb teal title "AMR synchronized", \
  "" using ($2==1 && $3==1 && $6==1 ? $8 : 1/0):9 w p pt 1 ps 2 lw 3 lc rgb red title "AMR subcycled"
set title "Uniform magnetic error by degree"
set ylabel "One-period L2 error × n³"
set key bottom center horizontal maxrows 2 font ",15" spacing 1.2
set yrange [-0.37:1.65]
set ytics 0,0.25,1.5
label(k) = (k==1 ? "All degrees" : k==2 ? "Degree ≥ 4" : k==3 ? "Degree 2" : k==4 ? "Degree 3" : "Degrees 0–1")
color(k) = (k==1 ? navy : k==2 ? red : k==3 ? blue : k==4 ? teal : "#aa7100")
plot for [k=1:5] "fields.csv" using (strcol(1) eq "strip" && strcol(4) eq "hlld" && strcol(5) eq "cfl" && $7==1 ? $6 : 1/0):($6**3 * (k==1 ? $8 : k==2 ? $22 : k==3 ? $20 : k==4 ? $21 : sqrt($18**2+$19**2))) w lp pt 7 ps 1 lw 3 lc rgb color(k) title label(k)
unset multiplot
