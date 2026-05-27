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


set terminal epslatex size 4.0, 2.0 standalone color solid 9
 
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
if (!exists("si")) si="0"
if (!exists("nx")) nx="0"
if (!exists("ny")) ny="0"
if (!exists("dT")) dT="0"
if (!exists("aname")) aname='test'
if (!exists("org_name")) org_name="test"
if (!exists("casename")) casename='test'



oname = sprintf('%s%06d.tex', aname , nn)
ifile = sprintf('%s%06d.csv', file01, nn)
# print ifile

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
system("mkdir -p cont_dat")
set contour base
set cntrparam levels discrete 0.0
unset surface
dat_name=sprintf("cont_dat/cont_%d.dat",nn)
set table dat_name
sp \
ifile u 1:2:($22)
unset table
unset contour

set contour base
set cntrparam levels discrete 0.0
unset surface
dat_name2=sprintf("cont_dat/cont2_%d.dat",nn)
set table dat_name2
sp \
ifile u 1:2:($14)
unset table
unset contour

# dat_name_c_f=sprintf("cont_dat/cont22_%d.dat",nn)
# dat_name_c_s=sprintf("cont_dat/cont14_%d.dat",nn)
# dat_name_cross=sprintf("cont_dat/cross_%d.dat",nn)

dirname=sprintf("%s/results/csv",org_name) 
filename =sprintf("%sstat.csv",aname)
file00=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', dirname, casename, mu, nx, ny, dT, filename)

Dp=2
xc=15
yc=5
wh=3 #water height
g=1.00
D=1.00

aj = 1.0/(D/2)
cj = 1.0e+0

dT = real(dT)
st_num=10.0
# fps=100.0
fps=20.0

row=int(nn* (1.0/dT/st_num/fps)) 
print row

aa = 6.0e-5
bb = aa/1.5
tht = 15.0*pi/180.0
cs  = cos(tht)
sn  = sin(tht)

nondim_x=D

nondim_t=sqrt(D/g)

real_tt=nn/fps
tt=real_tt/nondim_t


#TT,xx, yy, theta
stats file00 using 1 every ::row::row nooutput
TT = STATS_min
stats file00 using 20 every ::row::row nooutput
xx=STATS_min*aj
# xx=STATS_min*aj
stats file00 using 21 every ::row::row nooutput
yy=STATS_min*aj-wh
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
# # これで等高線のデータを取得
# system("mkdir -p cont_dat")
# set view map
# unset surface
# set contour base
# set cntrparam levels incremental -1.0, 0.2, 1.0
# dat_name = sprintf("cont_dat/cont_%d.dat", nn)
# set table dat_name
# splot ifile u ($1*aj):($2*aj):($9*cj)
# unset table
# unset contour



# # # set view map
# # # unset surface
# # # set contour base
# # # levels = "-1.0 -0.5 0.0 0.5 1.0"
# # # do for [i=1:words(levels)] {
    # # # lev = word(levels, i)
    # # # set cntrparam levels discrete lev
    # # # dat_name = sprintf("cont_dat/cont_%d_%s.dat", nn, lev)
    # # # set table dat_name
    # # # splot ifile u ($1*aj):($2*aj):($9*cj)
    # # # unset table
# # # }
# # # unset contour
	
####################################################################################################
	
set size ratio -1
set lmargin screen 0.15
set rmargin screen 0.70
set bmargin screen 0.17
set tmargin screen 0.85

####################################################################################################
####################################################################################################
set format '$%g$'
set samples 1000

set xlabel '{\Large $x^{*}$ [\SI{}{-}]}' offset 0,0.5
set xrange [0.3:1.3]
set xtics 0.2 offset 0,0.1
set mxtics 2

set ylabel '{\Large $y^{*}$ [\SI{}{-}]}' offset 0.0,0.0
set yrange [-0.2:0.8]
set ytics 0.2 offset 0.3,0
set mytics 2

set cblabel '{\Large $\hat{\phi}_{g}$ [\SI{}{-}]}' offset 2.0,0.0
set cbrange [0:1]
set cbtics 0.5 offset -0.3,0
set mcbtics 5
set palette defined (\
	0 '#9DC3E6',\
	0.5 'white',\
	1 '#FFF2CC	')

# set cblabel '{\Large $\psi$ [\SI{}{-}]}' offset 0.2,0.0
# set cbrange [-30:30]
# set cbtics 10 offset -0.3,0
# set mcbtics 5
# set palette defined ( \
  # 0.00 '#0000FF', \
  # 0.10 '#00BFFF', \
  # 0.20 '#00FF00', \
  # 0.30 '#ADFF2F', \
  # 0.40 '#FFA500', \
  # 0.50 '#FFFFFF', \
  # 0.60 '#FF69B4', \
  # 0.70 '#FF0000', \
  # 0.80 '#8B0000', \
  # 0.90 '#800080', \
  # 1.00 '#000000' )
  

set colorbox vert user origin graph 1.1,0 size graph 0.05,1






####################################################################################################
####################################################################################################

aaa = sprintf('{\Large $t^{*} = $ %4.2f [\SI{}{-}]}',tt)
set label 1 at graph 0.5,1.10 aaa front


set obj 92 circle at 0.0, 0.0 size Dp*0.5 fc rgb 'black' lw 2 front
# set obj 93 circle at +(Dp*0.2)*cos(theta)-Dp*0.2*sin(theta),+(Dp*0.2)*sin(theta)+Dp*0.2*cos(theta) size Dp*0.03 fs solid noborder fc rgb 'black' front
# set obj 94 circle at -(Dp*0.2)*cos(theta)-Dp*0.2*sin(theta),-(Dp*0.2)*sin(theta)+Dp*0.2*cos(theta) size Dp*0.03 fs solid noborder fc rgb 'black' front
# set obj 95 circle at 0.0, 0.0 size Dp*0.3 arc [180+mouth:mouth] nowedge fc rgb 'black' lw 2 front

devide_row_num=devide_colum_num=1
phihatG(phiR, phiG, phit) = (abs(phit) <= 0.5 ? phiG : phiG + phiR)

plot \
ifile u ($1*aj-xx):($2*aj-wh-yy):(phihatG($11,$12,$13)*cj) w image t '',\
dat_name  u ($1*aj-xx):($2*aj-wh-yy) w l lw 2 lc rgb 'red' t '',\
dat_name2  u ($1*aj-xx):($2*aj-wh-yy) w l lw 2 lc rgb 'blue' t '',\
for [k=0:9] file00 u \
    ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? column(35+6*k)*aj-xx : 1/0 ) : \
    ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? column(36+6*k)*aj-wh-yy : 1/0 ) \
    every ::row::row \
    w p pt 7 ps 0.5 lc rgb 'forest-green' notitle, \

# for [k=0:9] file00 u \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? column(35+6*k)*aj : 1/0 ) : \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? column(36+6*k)*aj-wh : 1/0 ) : \
    # (column(37+6*k)*aa*aj):(column(38+6*k)*aa*aj) \
    # every ::row::row \
    # w vector lw 2 lc rgb 'forest-green' nohead notitle, \
# for [k=0:9] file00 u \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? (column(35+6*k)+column(37+6*k)*aa)*aj : 1/0 ) : \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? (column(36+6*k)+column(38+6*k)*aa)*aj-wh : 1/0 ) : \
    # ((-cs*column(37+6*k)+sn*column(38+6*k))*aj*bb) : \
    # (-( sn*column(37+6*k)+cs*column(38+6*k))*aj*bb) \
    # every ::row::row \
    # w vector lw 2 lc rgb 'forest-green' nohead notitle, \
# for [k=0:9] file00 u \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? (column(35+6*k)+column(37+6*k)*aa)*aj : 1/0 ) : \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? (column(36+6*k)+column(38+6*k)*aa)*aj-wh : 1/0 ) : \
    # ((-cs*column(37+6*k)-sn*column(38+6*k))*aj*bb) : \
    # (-(-sn*column(37+6*k)+cs*column(38+6*k))*aj*bb) \
    # every ::row::row \
    # w vector lw 2 lc rgb 'forest-green' nohead notitle, \





# for [k=0:9] file00 u \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? column(35+6*k)*aj-xx : 1/0 ) : \
    # ( (column(35+6*k)!=0 || column(36+6*k)!=0) ? column(36+6*k)*aj-wh-yy : 1/0 ) \
    # every ::row::row \
    # w p pt 7 ps 0.5 lc rgb 'black' notitle, \




# dat_name_c_f  u ($1*aj-xx):($2*aj-wh-yy) w l lw 1 lc rgb 'red' t '',\
# dat_name_c_s  u ($1*aj-xx):($2*aj-wh-yy) w l lw 1 lc rgb 'blue' t '',\
# dat_name_cross  u ($1*aj-xx):($2*aj-wh-yy) w p pt 7 ps 1 lc rgb 'green' t '',\




# plot \
# ifile     u ($1*aj-xx):($2*aj-wh-yy):($13*cj) w image t '',\
# ifile     u ($1*aj-xx):($2*aj-wh-yy):($31*aa*aj):($32*aa*aj) ev devide_row_num:devide_colum_num:1:1 with vector lw 2 lc rgb 'forest-green' nohead title "",\
# ifile     u (($1+$31*aa)*aj-xx):(($2+$32*aa)*aj-wh-yy):((-cs*$31+sn*$32)*aj*bb):(-( sn*$31+cs*$32)*aj*bb) ev devide_row_num:devide_colum_num:1:1 with vector lw 2 lc rgb 'forest-green' nohead title "",\
# ifile     u (($1+$31*aa)*aj-xx):(($2+$32*aa)*aj-wh-yy):((-cs*$31-sn*$32)*aj*bb):(-(-sn*$31+cs*$32)*aj*bb) ev devide_row_num:devide_colum_num:1:1 with vector lw 2 lc rgb 'forest-green' nohead title "",\

# dat_name  u ($1*aj):($2*aj-wh) w l lw 1 lc rgb 'red' t '',\

# 11 phim  12 phif 13 phit 22 lvf
####################################################################################################
####################################################################################################

unset multiplot
reset
