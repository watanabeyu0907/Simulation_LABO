set terminal epslatex standalone header \
" \
\\usepackage{arev}\n \
\\usepackage[]{arevmath}\n \
\\usepackage{amssymb, amsmath, bm, color, xcolor}\n \
\\usepackage{textcomp}\n \
\\usepackage{siunitx}[=v2]\n \
\\DeclareMathSymbol{I}{\\mathalpha}{extraitalic}{30}\n \
\\DeclareMathSymbol{a}{\\mathalpha}{extraitalic}{50}\n \
\\DeclareMathSymbol{f}{\\mathalpha}{extraitalic}{55}\n \
\\DeclareMathSymbol{i}{\\mathalpha}{extraitalic}{58}\n \
\\DeclareMathSymbol{l}{\\mathalpha}{extraitalic}{61}\n \
\\DeclareMathSymbol{u}{\\mathalpha}{extraitalic}{70}\n \
\\DeclareMathSymbol{v}{\\mathalpha}{extraitalic}{71}\n \
\\DeclareMathSymbol{w}{\\mathalpha}{extraitalic}{72}\n \
\\DeclareMathSymbol{x}{\\mathalpha}{extraitalic}{73}\n \
\\sisetup{math-micro={\\usefont{T1}{phv}{m}{n}\\text{\\textmu}}}\n \
"
# " \
# \\usepackage{amssymb, amsmath, bm}\n\
# \\usepackage{siunitx}\n \
# "


# \\renewcommand{\\familydefault}{\\sfdefault}\n \
# \\renewcommand{\\normalsize}{\\fontsize{14pt}{16pt}\\selectfont}\n \

set terminal epslatex size 8.0, 1.6 standalone color solid 9
set encoding utf8
set datafile separator ","
 
set tics front 
set border front
set border lw 2
set size ratio 1

if (!exists("file00")) file00='test'
if (!exists("file01")) file01='test'
if (!exists("mu")) mu="0"
if (!exists("nx")) nx="0"
if (!exists("ny")) ny="0"
if (!exists("dT")) dT="0"
if (!exists("cT")) cT="0"
if (!exists("aname")) aname='test'
if (!exists("org_name")) org_name="test"
if (!exists("casename")) casename='test'
oname = sprintf('%s.tex', file00)
set output oname

filename =sprintf("%sstat.csv",aname)

nx="40"
ny="120"
file01_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)
nx="80"
ny="240"

file02_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)
nx="160"
ny="480"
file03_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)
nx="320"
ny="960"
file04_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)


# fileref_01="ref/Falling_Cylinder_Cheng(2020)_Velocity_case40.csv"
# fileref_02="ref/Falling_Cylinder_Cheng(2020)_Velocity_case80.csv"
# fileref_03="ref/Falling_Cylinder_Cheng(2020)_Velocity_case160.csv"
# fileref_04="ref/Falling_Cylinder_GLOWINSKI(2000)_Velocity_Nx192.csv"

fileref_01="99_Gnu_codes/99_reference/Falling_cylinder_Glowinski(2001)/Falling_Cylinder_GLOWINSKI(2000)_Position.csv"

set multiplot

# レイノルズ数ごとに色を設定（見やすいようにトーンも考慮）
set style line 1   lt 1 lw 4      lc rgb '#1f77b4' dt solid     # Re1, 方法A
set style line 2   lt 1 lw 4      lc rgb '#1f77b4' dt 3          # Re1, 方法B
set style line 3   lt 1 lw 4      lc rgb '#ff7f0e' dt solid     # Re2, 方法A
set style line 4   lt 1 lw 4      lc rgb '#ff7f0e' dt 3          # Re2, 方法B
set style line 5   lt 1 lw 4      lc rgb '#2ca02c' dt solid     # Re3, 方法A
set style line 6   lt 1 lw 4      lc rgb '#2ca02c' dt 3          # Re3, 方法B
set style line 7   lt 1 lw 4      lc rgb '#d62728' dt solid     # Re4, 方法A
set style line 8   lt 1 lw 4      lc rgb '#d62728' dt 3          # Re4, 方法B
set style line 9   lt 1 lw 4      lc rgb '#9467bd' dt solid          
set style line 10  lt 1 lw 4      lc rgb '#9467bd' dt 3 

####################################################################################################
####################################################################################################
set format '$%g$'
set size ratio 0.33

# set logscale y

aa=1.0e0
xc=5.0
# yc=13.0/2.0
yc=3.0

cT=real(cT)
set format x '$%g$'
set xlabel '{\Large Time $t$ [-]}' offset 0,0.3
set xrange [0.0:cT]
set xtics cT/5 offset 0.0, 0
set mxtics 2

# set format y '$%g$'
# set ylabel '{Center of mass $y$ [cm]}' offset 0.0, -0.5
# set yrange [0:2*yc]
# set ytics yc offset 0.5, 0
# set mytics 5

set format y '$%g$'
set ylabel '{Center of mass $y$ [-]}' offset 0.0, -0.5
set yrange [0.0:6.0]
set ytics 2.0 offset 0.5, 0
set mytics 2



# set key width 0  right top box opaque spacing 1.3 samplen 1 Left reverse
set key width 0 spacing 2.0 samplen 2 noopaque at screen 0.950,0.880 Right
# unset key

####################################################################################################
####################################################################################################

set lmargin screen 0.10
set rmargin screen 0.80
set bmargin screen 0.23
set tmargin screen 0.90

####################################################################################################
####################################################################################################

set palette defined (0 '#ffffff',\
                     1 '#00008b',\
					 2 '#2ca9e1',\
					 3 '#008000',\
					 4 '#c8c800',\
					 5 '#ff0000',\
					 6 '#1a1a1a') positive

set samples 400

####################################################################################################
####################################################################################################
set key autotitle columnhead
set key font ",6"

set style line 100  lt 1 lw 4 lc rgb '#000000' dt 3   # Reference (black dashed)

plot \
file01_og u 1:($21*aa+yc) w l ls 1 title "Present Nx=40",\
file02_og u 1:($21*aa+yc) w l ls 3 title "Present Nx=80",\
file03_og u 1:($21*aa+yc) w l ls 5 title "Present Nx=160",\
fileref_01 u 1:2 w l ls 100 title "DLM/FD (Glowinski et al. 2001)",\


# file04_og u 1:($21*aa+yc) w l ls 7 title "Present Nx=320",\

# 17_yy 18 up_yy
# file04_og u 1:($18*aa) w l ls 7 title '$\\theta = 330^{\\circ}$'


####################################################################################################
####################################################################################################

unset multiplot
reset


