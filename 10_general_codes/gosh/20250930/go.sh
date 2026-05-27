export OMP_NUM_THREADS=64
export KMP_AFFINITY=balanced
nohup numactl --cpunodebind=0 --membind=0 ./main_bdi_21.out -s set_bdi_d050_L05_re0000100.csv -o bdi_d050_L05_re0000100.csv -f 24


