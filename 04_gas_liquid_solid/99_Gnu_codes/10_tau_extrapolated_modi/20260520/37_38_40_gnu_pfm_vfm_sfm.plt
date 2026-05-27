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

filename =sprintf("%sstat.csv",aname)


file01_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu1,nx,ny,dT,filename)

set multiplot

# レイノルズ数ごとに色を設定（見やすいようにトーンも考慮）
# set style line 1   lt 1 lw 4      lc rgb '#1f77b4' dt solid     # Re1, 方法A
set style line 1   lt 1 lw 6      lc rgb '#1f77b4' dt solid     # Re1, 方法A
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
set size ratio 0.5

# set logscale y

R_i=Dp/2.0
R_o=lx/2.0
Omega=2*pi*rpm/60
nondim_x=R_o/2.0      ##x=x* nondim_x
nondim_t=1.0/Omega    ##t=t* nondim_t
nondim_Tq=ro1*R_i**4*Omega**2 ##Tq=Tq* nondim_Tq


aj=1.0/nondim_x
aa=ro1*R_i**2*Omega**3
bb=1.0e2



anl_Tq = (4*pi*mu1*Omega*R_i**2*R_o**2)/(R_o**2-R_i**2)
nondim_anl_Tq=anl_Tq/nondim_Tq

set format x '$%g$'
set xlabel '{\Large Time $t^{*}$ [-]}' offset 0,0.0
set xrange [0.0:2.0]
set xtics 1.0 offset 0.0, 0
set mxtics 5

set format y '$%g$'
set ylabel '{Torque $T^{*}$ [-]}' offset -1.0, 0.0
set yrange [-10:50]
set ytics 10 offset 0.0, 0
set mytics 5




set key width 22 spacing 2.0 samplen 0.0 noopaque at screen 0.730,0.880 Right

# set key width 42 spacing 2.0 samplen 2.0 noopaque at screen 0.730,0.880 Right
set key autotitle columnhead
set key Left

# unset key

####################################################################################################
####################################################################################################
set lmargin screen 0.15
set rmargin screen 0.80
set bmargin screen 0.27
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


set style line 21 lw 4 pt 6  ps 1.4 lc rgb '#1f77b4' dt 3 
set style line 22 lw 4 pt 4  ps 1.4 lc rgb '#ff7f0e' dt 3 
set style line 23 lw 4 pt 8  ps 1.4 lc rgb '#2ca02c' dt 3 
set style line 24 lw 4 pt 12 ps 1.4 lc rgb '#9467bd' dt 3 






plot \
nondim_anl_Tq w l ls 21 title 'analytical',\
file01_og u ($1/nondim_t):($38/nondim_Tq) w l ls 1 title  'Numerical $\boldsymbol{\tau}_{\boldsymbol{u}_{BDI}}$' ,\
file01_og u ($1/nondim_t):($46/nondim_Tq) w l ls 3 title  'Numerical $\boldsymbol{\tau}_{\boldsymbol{u}_e}$',\
file01_og u ($1/nondim_t):($52/nondim_Tq) w l ls 5 title  'Numerical $\boldsymbol{\tau}_{\dot{\boldsymbol{\gamma}}_e}$', \





# file01_og u ($1/nondim_t):($58/nondim_Tq) w l ls 7 title  'Numerical $\boldsymbol{\tau}_e$',\




# file01_og u ($1/nondim_t):($37/nondim_Tq) w l ls 1 title "pm",\
# file01_og u ($1/nondim_t):($40/nondim_Tq) w l ls 5 title  "sm",\
# file01_og u ($1/nondim_t):(($37+$38+$40)/nondim_Tq) w l ls 7 title "total",\

####################################################################################################
####################################################################################################

unset multiplot
reset


