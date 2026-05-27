export OMP_NUM_THREADS=64
export KMP_AFFINITY=balanced
OUTDIR="results/csv/Case117.00dxNx128Ny128dT0.000003"
LOGNAME="log_Case4.out"
LOGPATH="$OUTDIR/$LOGNAME"
# check not done before
if [ -f "$LOGPATH" ]; then
    echo "ERROR: Exist log file" >&2
    exit 1
fi
nohup numactl --cpunodebind=1-3 --membind=1-3 ./main_bdi_21.out -s set_bdi_Case9_e6.csv \
  > >(tee "$LOGNAME" "$LOGPATH") 2>&1 &

