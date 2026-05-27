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


set terminal epslatex size 4.2, 3.0 standalone color solid 9
 
set encoding utf8
# set datafile separator ','

#set view map
 
# set pm3d at b
# set pm3d map
# set pm3d interpolate 5, 5
 
set tics front 
set border front
set border lw 2
set size ratio 1

 
# unset border
# unset key
# nn = 900
if (!exists("file01")) file01='test'
if (!exists("nn")) nn=0
if (!exists("rpm")) rpm=0
if (!exists("mu")) mu="0"
if (!exists("nx")) nx="0"
if (!exists("ny")) ny="0"
if (!exists("dT")) dT="0"
if (!exists("aname")) aname='test'
if (!exists("org_name")) org_name="test"
if (!exists("casename")) casename='test'



oname = sprintf('%s%06d.tex', aname , nn)
ifile = sprintf('%s%06d.csv', file01, nn)
print ifile

set output oname


# set output out01
# set multiplot layout 1, 2 title'' # row,col
set multiplot

set style line 100 lt 1 lw 4 ps 2 lc rgb '#7f7f7f' # gray
set style line 101 lt 1 lw 4 ps 2 lc rgb '#d62728' # red
set style line 102 lt 1 lw 4 ps 2 lc rgb '#1f77b4' # blue
set style line 103 lt 1 lw 4 ps 2 lc rgb '#2ca02c' # green
set style line 104 lt 1 lw 4 ps 2 lc rgb '#ff7f0e' # orange
set style line 105 lt 1 lw 4 ps 2 lc rgb '#17becf' # light-blue
set style line 106 lt 1 lw 4 ps 2 lc rgb '#9467bd' # purple
set style line 107 lt 1 lw 4 ps 2 lc rgb '#bcbd22' # yellow
set style line 108 lt 1 lw 4 ps 2 lc rgb '#e377c2' # orchid
set style line 109 lt 1 lw 4 ps 2 lc rgb '#8c564b' # brown
 
set style line 110 lt 1 lw 4 ps 2 lc rgb '#c7c7c7' # gray
set style line 111 lt 1 lw 4 ps 2 lc rgb '#ff9896' # red
set style line 112 lt 1 lw 4 ps 2 lc rgb '#aec7e8' # blue
set style line 113 lt 1 lw 4 ps 2 lc rgb '#98df8a' # green
set style line 114 lt 1 lw 4 ps 2 lc rgb '#ffbb78' # orange
set style line 115 lt 1 lw 4 ps 2 lc rgb '#9edae5' # light-blue
set style line 116 lt 1 lw 4 ps 2 lc rgb '#c5b0d5' # purple
set style line 117 lt 1 lw 4 ps 2 lc rgb '#dbdb8d' # yellow
set style line 118 lt 1 lw 4 ps 2 lc rgb '#f7b6d2' # orchid
set style line 119 lt 1 lw 4 ps 2 lc rgb '#c49c94' # brown

set style line 120 lt 1 lw 4 ps 2 lc rgb '#4d4d4d' #gray
set style line 121 lt 1 lw 4 ps 2 lc rgb '#991c1c' #red
set style line 122 lt 1 lw 4 ps 2 lc rgb '#165380' #blue
set style line 123 lt 1 lw 4 ps 2 lc rgb '#154d15' #green
set style line 124 lt 1 lw 4 ps 2 lc rgb '#cc650a' #orange
set style line 125 lt 1 lw 4 ps 2 lc rgb '#118b99' #light-blue
set style line 126 lt 1 lw 4 ps 2 lc rgb '#4f3766' #purple
set style line 127 lt 1 lw 4 ps 2 lc rgb '#808017' #yellow
set style line 128 lt 1 lw 4 ps 2 lc rgb '#995083' #orchid
set style line 129 lt 1 lw 4 ps 2 lc rgb '#4d2f29' #brown



####################################################################################################
####################################################################################################

set contour base
set cntrparam levels discrete 0.5
unset surface

dat_name=sprintf("cont_dat/cont_%d.dat",nn)
set table dat_name
sp \
ifile u 1:2:($12)
unset table
unset contour




dirname=sprintf("%s/results/csv",org_name) 
filename =sprintf("%sstat.csv",aname)
file00=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', dirname, casename, mu, nx, ny, dT, filename)

Dp=1.1
xc=5.0
yc=6.5
aj = 1.0e1
cj = 1.0e0

dT = real(dT)
st_num=10.0
fps=100.0
row=int(nn* (1.0/dT/st_num/fps)) 
print row

aa = 1.0e-1
bb = aa/3
tht = 15.0*pi/180.0
cs  = cos(tht)
sn  = sin(tht)


real_nx=real(nx)
real_ny=real(ny)
row_num=10
devide_row_num=real_nx/row_num
devide_colum_num=real_ny/row_num


tt=nn/fps


#TT,xx, yy, theta
stats file00 using 1 every ::row::row nooutput
TT = STATS_min
stats file00 using 20 every ::row::row nooutput
xx=STATS_min*aj
# xx=STATS_min*aj
stats file00 using 21 every ::row::row nooutput
yy=STATS_min*aj
# yy=STATS_min*aj
stats file00 using 28 every ::row::row nooutput
theta=STATS_min

print TT
print xx
print yy 
print theta
print sprintf("row=%d → TT=%g, xx=%g, yy=%g, theta=%g", row, TT, xx, yy, theta)

mouth = 180*theta/pi -360*floor((180*theta/pi)/360)


####################################################################################################
####################################################################################################
	
set size ratio -1

set lmargin screen 0.22
set rmargin screen 0.88
set bmargin screen 0.17
set tmargin screen 0.91

####################################################################################################
####################################################################################################
set format '$%g$'
set samples 1000

set xlabel '{\Large $x$ [\SI{}{dm}]}' offset 0,0.5
set xrange [-xc:xc]
set xtics xc offset 0,0.1
set mxtics 5

set ylabel '{\Large $y$ [\SI{}{dm}]}' offset 0.8,0.0
set yrange [-yc:yc]
set ytics yc offset 0.3,0
set mytics 5

# set cblabel '{\Large $\phi_\text{gas}$ [\SI{}{-}]}' offset 0.2,0.0
# set cbrange [0:1]
# set cbtics 0.5 offset -0.3,0
# set mcbtics 5


# set cblabel '{\Large $u_{x}$ $ \times 10^{2}$ [\SI{}{/s}]}' offset 0.2,0.0
set cblabel '{\Large $|\bm{u}|$  [\SI{}{m/s}]}' offset 0.2,0.0
set cbrange [0.0:3.0]
set cbtics 1.0 offset -0.3,0
set mcbtics 5

set palette defined ( \
    0.00 '#f5c446', \
    0.15 '#d89b54', \
    0.30 '#e7d9b4', \
    0.50 '#ffffff', \
    0.65 '#b0d4df', \
    0.80 '#4d96b6', \
    1.00 '#4caf6b'  \
)

# set palette defined ( \
    # 0    '#f5d66d', \
    # 0.2  '#d9b079', \
    # 0.4  '#ffffff', \
    # 0.6  '#89c3d1', \
    # 0.8  '#247da5', \
    # 1    '#62b36f'  \
# )

set colorbox vert user origin graph 1.1,0 size graph 0.05,1


####################################################################################################
####################################################################################################

aaa = sprintf('{\Large $t = $ %4.4f [\SI{}{s}]}',tt)
set label 1 at graph 0.5,1.06 aaa front


set obj 92 circle at xx, yy size Dp*0.5 fc rgb 'black' lw 2 front
set obj 93 circle at xx+(Dp*0.2)*cos(theta)-Dp*0.2*sin(theta),yy+(Dp*0.2)*sin(theta)+Dp*0.2*cos(theta) size Dp*0.03 fs solid noborder fc rgb 'black' front
set obj 94 circle at xx-(Dp*0.2)*cos(theta)-Dp*0.2*sin(theta),yy-(Dp*0.2)*sin(theta)+Dp*0.2*cos(theta) size Dp*0.03 fs solid noborder fc rgb 'black' front
set obj 95 circle at xx, yy size Dp*0.3 arc [180+mouth:mouth] nowedge fc rgb 'black' lw 2 front



plot \
ifile u ($1*aj):($2*aj): (sqrt($4*$4+$5*$5)*cj) w image t '',\
dat_name u ($1*aj):($2*aj) w l lw 1 lc rgb 'red' t '',\
ifile using ($1*aj):($2*aj):($4*aa*aj):($5*aa*aj) ev devide_row_num:devide_colum_num:1:1 with vector lw 2 lc rgb 'forest-green' nohead title "",\
ifile using (($1+$4*aa)*aj):(($2+$5*aa)*aj):((-cs*$4+sn*$5)*aj*bb):(-( sn*$4+cs*$5)*aj*bb) ev devide_row_num:devide_colum_num:1:1 with vector lw 2 lc rgb 'forest-green' nohead title "",\
ifile using (($1+$4*aa)*aj):(($2+$5*aa)*aj):((-cs*$4-sn*$5)*aj*bb):(-(-sn*$4+cs*$5)*aj*bb) ev devide_row_num:devide_colum_num:1:1 with vector lw 2 lc rgb 'forest-green' nohead title "",\

 
####################################################################################################
####################################################################################################

unset multiplot
reset
