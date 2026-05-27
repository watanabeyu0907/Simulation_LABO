#!/bin/bash
#PJM -N omp
#PJM -g go20
#PJM -L rscgrp=regular-o
#PJM -L node=1
#PJM -L elapse=48:00:00
#PJM -o /work/go20/g73007/junk.out
#PJM -e /work/go20/g73007/junk.err
#PJM --omp thread=48

# OpenMP 設定
export OMP_NUM_THREADS=48

# # 実行ディレクトリを明示
cd /work/02/go20/g73007/simulation/03_solid_liquid/80_IBM_wata_md

# 出力ディレクトリ作成
OUTDIR="results/csv/LP_ro2_2.00e+01_Nx64Ny192dT1.00e-06"
mkdir -p "$OUTDIR"

LOGNAME="log_LP_ro2_20e+01_Nx64dT1.00e-06.out"
LOGPATH="$OUTDIR/$LOGNAME"

make
hostname

time ./main_bdi_21.out -s set_bdi_LP_ro2_20.csv \
  > >(tee "$LOGNAME" "$LOGPATH" > /dev/null) 2>&1
