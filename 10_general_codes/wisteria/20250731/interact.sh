#!/bin/bash
#PJM -N pre
#PJM --interact
#PJM -g go20
#PJM -L rscgrp=interactive-o
#PJM -L node=1
#PJM -L elapse=1:00:00
#PJM -o /work/go20/g73007/junk.out
#PJM -e /work/go20/g73007/junk.err
#PJM --omp thread=48 

rm /work/go20/g73007/junk.out
rm /work/go20/g73007/junk.err

export OMP_NUM_THREADS=48

echo $OMP_NUM_THREADS
LOG="log3_$(date +%Y%m%d).out"

exec > "$LOG" 2>&1
make
hostname

time ./main_bdi_cls_vof_01.out -s set_bdi_cls_vof.csv

