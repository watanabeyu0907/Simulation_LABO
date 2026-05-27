#!/bin/bash
#PJM -N pre
#PJM --interact
#PJM -g go20
#PJM -L rscgrp=interactive-o
#PJM -L node=1
#PJM -L elapse=1:00:00
#PJM --omp thread=48

export OMP_NUM_THREADS=48
export KMP_AFFINITY=balanced

OUTDIR="results/csv/LP_ro2_2.00e+01_Nx64Ny192dT1.00e-06"
mkdir -p "$OUTDIR"

LOGNAME="log_LP_ro2_20e+01_Nx64dT1.00e-06.out"
LOGPATH="$OUTDIR/$LOGNAME"

# 古いログを削除するか確認
[ -f "$LOGPATH" ] && rm -i "$LOGPATH"
if [ -f "$LOGPATH" ]; then
    echo "ERROR: Exist log file" >&2
    exit 1
fi

make
hostname

# --- ログを2箇所に保存 ---
time ./main_bdi_21.out -s set_bdi_LP_ro2_20.csv \
  > >(tee "$LOGNAME" "$LOGPATH" > /dev/null) 2>&1
