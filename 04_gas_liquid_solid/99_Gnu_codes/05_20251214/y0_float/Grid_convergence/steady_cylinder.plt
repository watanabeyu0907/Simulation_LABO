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

set terminal epslatex size 5.0, 2.0 standalone color solid 9
set encoding utf8
set datafile separator ","
set datafile missing "NaN"
 
set tics front 
set border front
set border lw 2

set size ratio 1

if (!exists("file00")) file00='test'
if (!exists("file01")) file01='test'
if (!exists("nn")) nn=0
oname = sprintf('%s.tex', file00)
# file01 = sprintf('%s.csv', file01)

set output oname


filename ="test2d_000s_stat.csv"

# folder_name="Joseph_2001"
# file_ref_name="Joseph_2001_fig12_"

file01="comp_ed_gnu.csv"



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
set size ratio 1.0

set logscale x 10
set format x '$10^{%L}$'

aa=1.0e2


set xlabel '{ Grid number $Nx$ [-]}' offset 0,0.3
set xrange [50:800]
set xtics ( \
    '$100$' 100, \
    '$200$' 200, \
    '$400$' 400 \
)

# unset xtics
# set format x '$10^{%L}$'
# set xtics ( \
    # '$10^{4}$' 1e4, \
    # '$10^{5}$' 1e5, \
    # '$10^{6}$' 1e6 \
# )
set mxtics 10


set logscale y 10
set format y '$10^{%L}$'
set ylabel '{ $|y|$ [cm]}' offset 0.5, 0.0
set yrange [1.0e-2:1.0e-0]
set ytics ( \
    '$10^{-0}$' 1e-0, \
    '$10^{-1}$' 1e-1, \
    '$10^{-2}$' 1e-2 \
)
set mytics 10




# set key default
# set key left top box opaque samplen 1 left reverse
# unset key
# set key width 3  left top box opaque spacing 1.3 samplen 1 Left reverse
# set key spacing 1.3 samplen 1 opaque at screen 0.850,0.880 



set key spacing 2.0 samplen 2 opaque at screen 0.850,0.880 
set key Left reverse
# unset key

####################################################################################################
####################################################################################################

set lmargin screen 0.23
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
# set key autotitle columnhead
# set key font ",12"

Stc = 11.0
A   = 35.0

# e_BD(x) = (x < Stc) ? 0 : sqrt(1 - Stc/x)
# e_Davis(x) = (x < Stc) ? 0 : (x - Stc)/(x + A)

set style line 1 pt 9 ps 0.6 lc rgb "#d62728"
set style line 2 lt 1 lw 4  lc rgb "black"

# set style line 1   lt 1 lw 4      lc rgb '#1f77b4' dt solid     # Re1, 方法A

# lc rgb "#1f77b4"  # blue
# lc rgb "#d62728"  # red

# ex0 = edry + 1 + edry  S t0  ln xc  x0  ,

f1(x)=2.0/x
f2(x)=2.0e-1/x
f3(x)=2.0e-2/x

plot \
    file01 u 1:(abs($2*aa)) w p pt 7 ps 3 lc rgb  "#0072B2" title "Present" , \
    f1(x)*aa w l lw 3 dt (6,4) lc rgb "black" title "$N^{-1}$" , \
	f2(x)*aa w l lw 3 dt (6,4) lc rgb "black" notitle, \
	f3(x)*aa w l lw 3 dt (6,4) lc rgb "black" notitle, \

	
	
# plot \
    # x w p pt 7 ps 1 lc rgb "#0072B2" title "{\\small Present}", \
    # x w p ls 1 title "{\\small Experiment(Joseph et al. 2001)}", \

	
	# e_BD(x) w l lw 3 dt 2 lc rgb 'black' notitle
    # x w l dt 2 lc rgb "red" title "y = x"



####################################################################################################
####################################################################################################

unset multiplot
reset

