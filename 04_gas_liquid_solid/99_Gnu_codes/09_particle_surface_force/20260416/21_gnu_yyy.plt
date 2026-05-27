set terminal epslatex standalone header \
" \
\\usepackage{arev}\n \
\\usepackage[]{arevmath}\n \
\\usepackage{amssymb, amsmath, bm, color, xcolor}\n \
\\usepackage{textcomp}\n \
\\usepackage{siunitx}[=v2]\n \
\\sisetup{math-micro={\\usefont{T1}{phv}{m}{n}\\text{\\textmu}}}\n \
"
# " \
# \\usepackage{amssymb, amsmath, bm}\n\
# \\usepackage{siunitx}\n \
# "
# # \\DeclareMathSymbol{I}{\\mathalpha}{extraitalic}{30}\n \
# # \\DeclareMathSymbol{a}{\\mathalpha}{extraitalic}{50}\n \
# # \\DeclareMathSymbol{f}{\\mathalpha}{extraitalic}{55}\n \
# # \\DeclareMathSymbol{i}{\\mathalpha}{extraitalic}{58}\n \
# # \\DeclareMathSymbol{l}{\\mathalpha}{extraitalic}{61}\n \
# # \\DeclareMathSymbol{u}{\\mathalpha}{extraitalic}{70}\n \
# # \\DeclareMathSymbol{v}{\\mathalpha}{extraitalic}{71}\n \
# # \\DeclareMathSymbol{w}{\\mathalpha}{extraitalic}{72}\n \
# # \\DeclareMathSymbol{x}{\\mathalpha}{extraitalic}{73}\n \

# \\renewcommand{\\familydefault}{\\sfdefault}\n \
# \\renewcommand{\\normalsize}{\\fontsize{14pt}{16pt}\\selectfont}\n \

# set terminal epslatex size 8.1, 2.4 standalone color solid 9
set terminal epslatex size 6.4, 1.6 standalone color solid 9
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

nx="192"
ny="64"
dT="1.00e-03"
file01_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)

nx="384"
ny="128"
dT="5.00e-04"
file02_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)

nx="768"
ny="256"
dT="2.50e-04"
file03_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)

# new version
nx="768"
ny="256"
dT="2.50e-04"
casename="center3_nonstp_bicg_"
file04_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)

# "C:\Users\yu_watanabe\Documents\LABO\Simulation\c_simulation\04_gas_liquid_solid\99_Gnu_codes\09_particle_surface_force\20260416\21_gnu_yyy.plt" line 238: warning: Cannot find or open file "09_particle_surface_force/arithmetic/20260416/3_3_sft_center/results/csv/center3_nonstp_bicg_mu8.79e-01Nx768Ny256dT2.50e-04/test2d_005s_stat.csv"

# "09_particle_surface_force/arithmetic/20260416/3_3_sft_center/results/csv/center3_nonstp_bicg_mu8.79e-01Nx768Ny256dT2.50e-04/test2d_005s_stat.csv"





# # # oldversion
# nx="192"
# ny="64"
# dT="1.00e-03"
# file01="09_particle_surface_force/arithmetic/20260329_Zhang2020/results/csv"
# casename="Zhang3_bicg_"
# filename="test2d_004s_stat.csv"
# file04_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)


# #smoothing 1×1
nx="768"
ny="256"
dT="2.50e-04"
file01="09_particle_surface_force/arithmetic/20260416/1_1_sft_center/results/csv"
casename="center1_bicg_"
filename="test2d_005s_stat.csv"
file05_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)







# casename="Zhang2_bicg_"
# file04_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)
# casename="Zhang3_bicg_"
# file05_og=sprintf('%s/%smu%sNx%sNy%sdT%s/%s', file01,casename,mu,nx,ny,dT,filename)


fileref_01="99_Gnu_codes/99_reference/Sinking_cylinder_Vella_2006/Fluid_structure_interaction2017_experiment.csv"
fileref_02="99_Gnu_codes/99_reference/Sinking_cylinder_Vella_2006/Fluid_structure_interaction2017_IBM.csv"
fileref_03="99_Gnu_codes/99_reference/Sinking_cylinder_Vella_2006/Lattice_Bolttzmann2019_Present.csv"
fileref_04="99_Gnu_codes/99_reference/Sinking_cylinder_Vella_2006/Lattice_Bolttzmann2019_Present_withoutCapillaryforce.csv"
fileref_05="99_Gnu_codes/99_reference/Sinking_cylinder_Vella_2006/Lattice_Bolttzmann2019_Connington2015.csv"


# fileref_01="99_Gnu_codes/99_reference/water_entry_P_Sun_Ocean_Engineering(2015)/Waterentry_P_Sun(2015)_Fig14_y_pos_BEM_modified.csv"
# fileref_02="99_Gnu_codes/99_reference/water_entry_P_Sun_Ocean_Engineering(2015)/Waterentry_P_Sun(2015)_Fig14_y_pos_EXP.csv"
# fileref_03="99_Gnu_codes/99_reference/water_entry_P_Sun_Ocean_Engineering(2015)/Waterentry_P_Sun(2015)_Fig14_y_pos_SPH.csv"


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
set size ratio 0.30

# set logscale y

D=1.0
xc=7.5
yc=2.5
wh=1.5
aa=1.0/D
bb=1.0e2

g=1.00
nondim_x=D
nondim_t=sqrt(D/g)

cT=real(cT)
cT=cT/nondim_t

set format x '$%g$'
set xlabel '{\Large Time $t^{*}$ [-]}' offset 0,0.0
set xrange [0.0:4.0]
# set xrange [0.0:0.5]
# # set xrange [0.070:0.095]

set xtics 1.0 offset 0.0, 0
set mxtics 5

set format y '$%g$'
set ylabel '{Center of mass $y^{*}$ [-]}' offset -1.0, 0.0
set yrange [-3:1]

# set yrange [-0.2:0.1]
# set ytics 0.1 offset 0.5, 0

set ytics 1.0 offset 0.0, 0
set mytics 5




# set format y '$%g$'
# set ylabel '{Center of mass $y$ [-]}' offset 0.0, -0.5
# set yrange [0:10]
# set ytics 10 offset 0.5, 0
# set mytics 5



# set key width 0  right top box opaque spacing 1.3 samplen 1 Left reverse
# set key vertical maxcols 1 width 0 spacing 3.0 samplen 3 noopaque at screen 0.950,0.880 Right


set key vertical at screen 0.820,0.880 right Left reverse spacing 2.3 samplen 2.0 noopaque
# set key at screen 0.680,0.880 right Left reverse width 0 spacing 2.5 samplen 2.0 noopaque maxcols 1
set key autotitle columnhead
# set key reverse
# set key Left
# set key maxcols 1

# unset key

####################################################################################################
####################################################################################################
set lmargin screen 0.10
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
modi_x=0.329

# modi_x_Nx100=0.329
# modi_x_Nx200=0.329
set style line 21 lw 2 pt 6  ps 1.4 lc rgb '#8c564b' dt 3 
set style line 22 lw 2 pt 4  ps 1.4 lc rgb '#e377c2' dt 3 
set style line 23 lw 2 pt 8  ps 1.4 lc rgb '#7f7f7f' dt 3 
set style line 24 lw 2 pt 12 ps 1.4 lc rgb '#bcbd22' dt 3 

plot \
file01_og u ($1/nondim_t):($21*aa-wh) w l ls 1 title 'Present Nx64',\
file02_og u ($1/nondim_t):($21*aa-wh) w l ls 3 title 'Present Nx128',\
file03_og u ($1/nondim_t):($21*aa-wh) w l ls 5 title 'Present Nx256 w/  $\mathbf{F}_{\mathrm{surf}}$',\
file04_og u ($1/nondim_t):($21*aa-wh) w l ls 7 title 'Present Nx256 w/o $\mathbf{F}_{\mathrm{surf}}$',\
fileref_01  every 3 u ($1):($2) w lp ls 21 title 'EXP. (Vella et al., 2006)' ,\
fileref_02  every 3 u ($1):($2) w lp ls 22 title 'IBM (Liu et al., 2017)' ,\
fileref_03  every 3 u ($1):($2) w lp ls 23 title 'LBM (Zhang et al., 2020)' ,\
fileref_04  every 3 u ($1):($2) w lp ls 24 title 'LBM w/o $\mathbf{F}_{\mathrm{surf}}$'

# file05_og u ($1/nondim_t):($21*aa-wh) w l ls 9 title 'Present smoothing $1 \times 1$',\



# file04_og u ($1/nondim_t):($21*aa-wh) w l ls 3 title "Present si 0.0",\
# file05_og u ($1/nondim_t):($21*aa-wh) w l ls 5 title "Present no surface tension to particle",\



# file02_og u ($1/nondim_t):($21*aa-wh) w l ls 3 title "Present Nx128",\
# file03_og u ($1/nondim_t):($21*aa-wh) w l ls 5 title "Present Nx256",\
# file04_og u ($1/nondim_t):($21*aa-wh) w l ls 7 title "Present si 0.0",\
# file05_og u ($1/nondim_t):($21*aa-wh) w l ls 9 title "Present no surface tension to particle",\

####################################################################################################
####################################################################################################

unset multiplot
reset


