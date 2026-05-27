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

set terminal epslatex size 4.8, 1.6 standalone color solid 9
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

nx="256"
ny="512"
dT="1.00e-04"
casename1="Hysing_Case2_bicg_"
file01_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename1,mu,nx,ny,dT,filename)
casename2="Hysing_Case2_mgbicg_"
file02_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename2,mu,nx,ny,dT,filename)
casename3="Hysing_Case2_mgcg_"
file03_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename3,mu,nx,ny,dT,filename)
casename4="Hysing_Case2_mgsor_"
file04_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename4,mu,nx,ny,dT,filename)



set multiplot

# レイノルズ数ごとに色を設定（見やすいようにトーンも考慮）
set style line 1   lt 1 lw 2      lc rgb '#1f77b4' dt solid     # Re1, 方法A
set style line 2   lt 1 lw 2      lc rgb '#1f77b4' dt 3          # Re1, 方法B
set style line 3   lt 1 lw 2      lc rgb '#ff7f0e' dt solid     # Re2, 方法A
set style line 4   lt 1 lw 2      lc rgb '#ff7f0e' dt 3          # Re2, 方法B
set style line 5   lt 1 lw 2      lc rgb '#2ca02c' dt solid     # Re3, 方法A
set style line 6   lt 1 lw 2      lc rgb '#2ca02c' dt 3          # Re3, 方法B
set style line 7   lt 1 lw 2      lc rgb '#d62728' dt solid     # Re4, 方法A
set style line 8   lt 1 lw 2      lc rgb '#d62728' dt 3          # Re4, 方法B
set style line 9   lt 1 lw 2      lc rgb '#9467bd' dt solid          
set style line 10  lt 1 lw 2      lc rgb '#9467bd' dt 3 

####################################################################################################
####################################################################################################
set format '$%g$'
set size ratio 0.5


aa=1.0
bb=1.0

cT=real(cT)
set format x '$%g$'
set xlabel '{\Large Time $t$ [s]}' offset 0,0.3
set xrange [0.0:cT]
set xtics cT/5 offset 0.0, 0
set mxtics 2

set format y '$10^{%L}$'

set logscale y 10   # y軸を対数スケールにする

# set ylabel '{Velocity $v_{y}$ [m/s]}' offset 0.0,0.0
# set ylabel '$L_2 \ \&\ L_\infty\ \text{of}\ |\nabla\cdot\bm{u}|\ [\mathrm{s}^{-1}]$' offset 0,-1.0
set ylabel '$L_2 \ \text{of}\ |\nabla\cdot\bm{u}|\ [\mathrm{s}^{-1}]$' offset 0,0.0

set yrange [1.0e-12:1e0]
set ytics 1.0e-12, 1.0e-4, 1.0e-0
set mytics 10


# set yrange [*:*]


# set xtics 1e-5, 1e-2, 1e-1  offset 0,-1
# set ytics 300 offset 0.5, 0



# set key width 0  right top box opaque spacing 1.3 samplen 1 Left reverse
set key width 0 spacing 2.0 samplen 1 noopaque at screen 0.950,0.880 Right
# unset key

####################################################################################################
####################################################################################################

set lmargin screen 0.15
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
set key font ",12"
plot \
file01_og u 1:($2*aa) w l ls 1 title 'Present bicg',\
file02_og u 1:($2*aa) w l ls 3 title 'Present mgbicg',\
file03_og u 1:($2*aa) w l ls 5 title 'Present mgcg',\
file04_og u 1:($2*aa) w l ls 7 title 'Present mgsor',\



# file01_og u 1:($2*aa) w l ls 1 title '{\hspace{-7em}\text{$St = 1.6\times10^{3}$}}',\



# file01_og u 1:($2*aa) w l ls 1 title '\text{$\theta = 30^{\circ}$}\hspace{0.6em}',\
# file02_og u 1:($2*aa) w l ls 3 title '\text{$\theta = 150^{\circ}$}',\
# file03_og u 1:($2*aa) w l ls 5 title '\text{$\theta = 210^{\circ}$}',\
# file04_og u 1:($2*aa) w l ls 7 title '\text{$\theta = 330^{\circ}$}'



# 17_yy 18 up_yy
# file04_og u 1:($18*aa) w l ls 7 title '$\\theta = 330^{\\circ}$'


####################################################################################################
####################################################################################################

unset multiplot
reset

