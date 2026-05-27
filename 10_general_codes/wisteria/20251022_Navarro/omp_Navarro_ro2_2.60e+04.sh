#!/bin/bash
#PJM -N omp
#PJM -g go20
#PJM -L rscgrp=regular-o
#PJM -L node=1
#PJM -L elapse=48:00:00
#PJM -o /work/go20/g73007/junk.out
#PJM -e /work/go20/g73007/junk.err
#PJM --omp thread=48

export OMP_NUM_THREADS=48
# --- メモリ破壊検出を有効化 ---
export MP_DETECT_MALLOC_FREE_ERROR=YES
# export MP_MALLOC_CHECK_=3
# export MALLOC_CHECK_=3      # GNU互換レイヤーでも検出可能にする
# export MALLOC_PERTURB_=204  # ヒープ初期化で破壊検出を促進


# # cd /work/02/go20/g73007/simulation/03_solid_liquid/21_bdim_basedibm/05_Largeparticle/inair_lx0.01m
cd $PJM_O_WORKDIR

CSVNAME="set_bdi_Navarro_ro2_2.60e+04.csv"
DIRNAME="Navarro_nodump_ro2_2.60e+04_Nx64Ny64dT1.00e-07"


LOGNAME="log_$DIRNAME.out"
OUTDIR="results/csv/$DIRNAME"
LOGPATH="$OUTDIR/$LOGNAME"
CODEDIR="$OUTDIR/code_backup"

mkdir -p "$CODEDIR"
if [ -f "$LOGPATH" ]; then 
	echo "ERROR: Exist log file" >&2 
	exit 1 
fi

for f in *.c *.h; do
    [ -f "$f" ] && cp -f "$f" "$CODEDIR/"
done

make
hostname

ulimit -c unlimited
gdb -batch \
    -ex "run" -ex "bt" -ex "quit" \
    --args ./main_bdi_21.out -s "$CSVNAME" \
  2>&1 | tee "$LOGPATH"
