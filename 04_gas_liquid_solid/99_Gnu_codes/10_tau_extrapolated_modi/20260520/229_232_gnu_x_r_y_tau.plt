set terminal epslatex standalone header \
" \
\\usepackage{arev}\n \
\\usepackage[]{arevmath}\n \
\\usepackage{amssymb, amsmath, bm, color, xcolor}\n \
\\usepackage{textcomp}\n \
\\usepackage{siunitx}[=v2]\n \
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

# set terminal epslatex size 8.1, 2.4 standalone color solid 9
set terminal epslatex size 5.4, 1.6 standalone color solid 9
set encoding utf8
set datafile separator ","
 
set tics front 
set border front
set border lw 2
set size ratio 1

if (!exists("file00")) file00='test'
if (!exists("file01")) file01='test'

if (!exists("lx"))  lx="0"
if (!exists("ly"))  ly="0"
if (!exists("ro1")) ro1="0"
if (!exists("ro2")) ro2="0"
if (!exists("mu1")) mu1="0"
if (!exists("mu2")) mu2="0"
if (!exists("gg"))  gg="0"
if (!exists("si"))  si="0"
if (!exists("nx"))  nx="0"
if (!exists("ny"))  ny="0"
if (!exists("cT"))  cT="0"
if (!exists("dT"))  dT="0"
if (!exists("rpm")) rpm="0"  ##rpm
if (!exists("Dp"))  Dp="0"
if (!exists("ro_p")) ro_p="0"

if (!exists("aname")) aname='test'
if (!exists("org_name")) org_name="test"
if (!exists("casename")) casename='test'
oname = sprintf('%s.tex', file00)
set output oname


st_num=10.0
fps=20.0
dT = real(dT)
cT=real(cT)
nn=cT*fps

filename_stat =sprintf("%sstat.csv",aname)
filename_core =sprintf("%s%06d.csv",aname,nn)


file01_stat=sprintf('%s/%smu%sNx%sNy%sdT%.2e/%s', file01,casename,mu1,nx,ny,dT,filename_stat)
file01_core=sprintf('%s/%smu%sNx%sNy%sdT%.2e/%s', file01,casename,mu1,nx,ny,dT,filename_core)

row=int(nn* (1.0/dT/st_num/fps)) 


R_i=Dp/2.0
R_o=lx/2.0
Omega=2*pi*rpm/60
nondim_x=R_i          ##x=x* nondim_x
nondim_t=1.0/Omega    ##t=t* nondim_t
nondim_tau2nd=ro1*R_i**2*Omega**3	  ##tau_2nd= tau_2nd* nondim_tau_2nd

aj=1.0/nondim_x
aa=1.0/nondim_tau2nd
bb=1.0e2

dx=lx/(nx-8)
print("dx: %f",dx)



tt=nn/fps



print file01_stat
print row

set multiplot

linewidth =1
pointsize =0.3
# レイノルズ数ごとに色を設定（見やすいようにトーンも考慮）
# # set style line 1   lt 1 lw linewidth lc rgb '#1f77b4' dt solid pt 6 ps pointsize
# # set style line 2   lt 1 lw linewidth lc rgb '#1f77b4' dt 3     pt 6 ps pointsize
# # set style line 3   lt 1 lw linewidth lc rgb '#ff7f0e' dt solid pt 6 ps pointsize
# # set style line 4   lt 1 lw linewidth lc rgb '#ff7f0e' dt 3     pt 6 ps pointsize
# # set style line 5   lt 1 lw linewidth lc rgb '#2ca02c' dt solid pt 6 ps pointsize
# # set style line 6   lt 1 lw linewidth lc rgb '#2ca02c' dt 3     pt 6 ps pointsize
# # set style line 7   lt 1 lw linewidth lc rgb '#d62728' dt solid pt 6 ps pointsize
# # set style line 8   lt 1 lw linewidth lc rgb '#d62728' dt 3     pt 6 ps pointsize
# # set style line 9   lt 1 lw linewidth lc rgb '#9467bd' dt solid pt 6 ps pointsize
# # set style line 10  lt 1 lw linewidth lc rgb '#9467bd' dt 3     pt 6 ps pointsize

set style line 1   lt 1 lw linewidth lc rgb '#4d1f77b4' dt solid pt 6 ps pointsize
set style line 2   lt 1 lw linewidth lc rgb '#4d1f77b4' dt 3     pt 6 ps pointsize

pointsize =0.3
set style line 3   lt 1 lw linewidth lc rgb '#4dff7f0e' dt solid pt 6 ps pointsize
set style line 4   lt 1 lw linewidth lc rgb '#4dff7f0e' dt 3     pt 6 ps pointsize

pointsize =0.1
set style line 5   lt 1 lw linewidth lc rgb '#4d2ca02c' dt solid pt 6 ps pointsize
set style line 6   lt 1 lw linewidth lc rgb '#4d2ca02c' dt 3     pt 6 ps pointsize


set style line 7   lt 1 lw linewidth lc rgb '#4dd62728' dt solid pt 6 ps pointsize
set style line 8   lt 1 lw linewidth lc rgb '#4dd62728' dt 3     pt 6 ps pointsize
set style line 9   lt 1 lw linewidth lc rgb '#4d9467bd' dt solid pt 6 ps pointsize
set style line 10  lt 1 lw linewidth lc rgb '#4d9467bd' dt 3     pt 6 ps pointsize


####################################################################################################


#TT,xx, yy, theta
stats file01_stat using 1 every ::row::row nooutput
TT = STATS_min
stats file01_stat using 20 every ::row::row nooutput
xx=STATS_min*aj
# xx=STATS_min*aj
stats file01_stat using 21 every ::row::row nooutput
yy=STATS_min*aj
# yy=STATS_min*aj
stats file01_stat using 24 every ::row::row nooutput
theta=STATS_min

print TT
print xx
print yy 
print theta
print sprintf("row=%d → TT=%g, xx=%g, yy=%g, theta=%g", row, TT, xx, yy, theta)


####################################################################################################
set format '$%g$'
set size ratio 0.5

# set logscale y



set format x '$%g$'
set xlabel '{\Large Radius $R^{*}$ [-]}' offset 0,0.0
set xrange [0.0:3]
set xtics 1.00 offset 0.0, 0
set mxtics 5

set format y '$%g$'
set ylabel '{\Large $\mathit{II}^{*}_{\tau}$   [\SI{}{-}]}' offset -1.0, 0.0
set yrange [-25:12]
set ytics 5 offset 0.0, 0
set mytics 5


set key width 22 spacing 2.0 samplen 0.0 noopaque at screen 0.730,0.880 Right
set key autotitle columnhead
set key Left

# unset key

####################################################################################################
####################################################################################################
set lmargin screen 0.15
set rmargin screen 0.80
set bmargin screen 0.27
set tmargin screen 0.80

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
aaa = sprintf('{\Large $t^{*} = $ %4.2f [\SI{}{-}]}',TT)
set label 1 at graph 0.5,1.20 aaa front



set style line 21 lw 2 pt 6  ps 0.5 lc rgb '#1f77b4' dt 3 
set style line 22 lw 2 pt 4  ps 0.5 lc rgb '#ff7f0e' dt 3 
set style line 23 lw 2 pt 8  ps 0.5 lc rgb '#2ca02c' dt 3 
set style line 24 lw 2 pt 12 ps 0.5 lc rgb '#9467bd' dt 3 


rr(x_cord,y_cord)=sqrt((x_cord-xx)**2 + (y_cord-yy)**2)
I2(tau_11, tau_12, tau_21, tau_22)=tau_11*tau_22-tau_12*tau_21


anl_I2_fluid(radi)=4*mu1**2*(Omega**2*R_o**4*R_i**4)/((R_o**2-R_i**2)**2*radi**4)
nondim_I2_fluid(radi)=anl_I2(radi)*aa


# anl_I2(x_cord,y_cord)=-4*mu1*(Omega**2*R_o**4*R_i**4)/((R_o**2-R_i**2)**2*(x_cord**2+y_cord**2)**2)


num=0

set object 1 rect from (0.01-2*dx)*aj, graph 0 to (0.01+2*dx)*aj, graph 1 fc rgb "gray" fillstyle solid 0.5 noborder
set object 2 rect from (0.02-2*dx)*aj, graph 0 to (0.02+2*dx)*aj, graph 1 fc rgb "gray" fillstyle solid 0.5 noborder


plot \
file01_core u (rr($1,$2)*aj):((-anl_I2_fluid(rr($1,$2))-I2(column(57),column(58),column(59),column(60)))*aa) w p ls 5 title 'Numerical $\boldsymbol{\tau}_{\dot{\boldsymbol{\gamma}}_e}$', \



# file01_core u (rr($1,$2)*aj):((-anl_I2_fluid(rr($1,$2))-I2(column(43),column(44),column(45),column(46)))*aa) w p ls 3 title 'Numerical $\boldsymbol{\tau}_{u_e}$', \


# file01_core u (rr($1,$2)*aj):((-anl_I2_fluid(rr($1,$2))-I2(column(25+num),column(26+num),column(27+num),column(28+num)))*aa) w p ls 1 title 'Numerical $\boldsymbol{\tau}_{u_{BDI}}$', \





# file01_core u (rr($1,$2)*aj):((anl_I2_fluid(rr($1,$2))-I2(column(67),column(68),column(69),column(70)))*aa) w p ls 7 title 'Numerical $\boldsymbol{\tau}_e$', \






# file01_core u (rr($1,$2)*aj):(-I2(column(57),column(58),column(59),column(60))*aa) \
# w p ls 5 title 'Numerical $\boldsymbol{\tau}_{\dot{\gamma}_e}$', \






# file01_core u (rr($1,$2)*aj):(-I2(column(67),column(68),column(69),column(70))*aa) \
# w p ls 7 title 'Numerical $\boldsymbol{\tau}_e$', \





# # plot \
# # file01_core u (rr($1,$2)*aj):(-I2(column(25+num),column(26+num),column(27+num),column(28+num))*aa) w p ls 1 title "Numerical", \

# # file01_core u (rr($1,$2)*aj):(-I2(column(57),column(58),column(59),column(60))*aa) w p ls 5 title '{Numerical $\boldsymbol{\tau}_{\dot{\boldsymbol{\gamma}}_e}$}', \
# # file01_core u (rr($1,$2)*aj):(-I2(column(67),column(68),column(69),column(70))*aa) w p ls 7 title '{Numerical $\boldsymbol{\tau}_e$}', \
# # file01_core u (rr($1,$2)*aj):(-I2(column(67),column(68),column(69),column(70))*aa+I2(column(57),column(58),column(59),column(60))*aa) w p ls 9 title '{Numerical $\boldsymbol{\tau}_e +-$}', \

# # anl_I2_fluid(x/aj)*aa w l lw 2 lc rgb "black" title "{Analytical}"




####################################################################################################
####################################################################################################

unset multiplot
reset


