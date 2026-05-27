export OMP_NUM_THREADS=64
export KMP_AFFINITY=balanced
# nohup numactl --cpunodebind=1-3 --membind=1-3 ./main_bdi_21.out -s set_bdi_Case4.csv  > log_Case4.out 2>&1 &
OUTDIR="results/csv/Case17.00dxNx128Ny128dT0.000003"
LOGNAME="log_Case4.out"
LOGPATH="$OUTDIR/$LOGNAME"
# check not done before
[ -f "$LOGPATH" ] && rm -i "$LOGPATH"
if [ -f "$LOGPATH" ]; then
    echo "ERROR: Exist log file" >&2
    exit 1
fi
nohup numactl --cpunodebind=1-3 --membind=1-3 ./main_bdi_21.out -s set_bdi_Case4.csv \
  > >(tee "$LOGNAME" "$LOGPATH" > /dev/null) 2>&1 &






