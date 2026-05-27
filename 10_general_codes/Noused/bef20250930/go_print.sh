export OMP_NUM_THREADS=64
export KMP_AFFINITY=balanced
numactl --cpunodebind=0-3 --membind=0-3 ./main_bdi_cls_vof_01.out -s set_bdi_cls_vof.csv 2>&1 | tee log_Nx256_rotate.out
