CSVNAME="set_bdi_cls_vof_Zhang2020_nondim.csv"
DIRNAME="apex2_bicg_mu8.79e-01Nx1536Ny512dT5.00e-05"

LOGNAME="log_$DIRNAME.txt"
OUTDIR="results/csv/$DIRNAME"
LOGPATH="$OUTDIR/$LOGNAME"
CODEDIR="$OUTDIR/code_backup"

mkdir -p "$CODEDIR"
# if [ -f "$LOGPATH" ]; then 
# 	echo "ERROR: Exist log file" >&2 
# 	exit 1 
# fi
for f in *.c *.h *.sh; do
    [ -f "$f" ] && cp -f "$f" "$CODEDIR/"
done

export OMP_NUM_THREADS=64
export KMP_AFFINITY=balanced
nohup numactl --cpunodebind=4-7 --membind=4-7 ./main_bdi_cls_vof_01.out -s "$CSVNAME" \
2>&1 | tee "$LOGPATH" > "$LOGNAME" &

# nohup numactl --cpunodebind=0-3 --membind=0-3 ./main_bdi_cls_vof_01.out -s "$CSVNAME" \
# 2>&1 | tee "$LOGPATH" > "$LOGNAME" &

# export OMP_PROC_BIND=true
# export OMP_PLACES=cores
# export OMP_NUM_THREADS=8
# nohup ./main_bdi_cls_vof_01.out -s "$CSVNAME" \
# 2>&1 | tee "$LOGPATH" > "$LOGNAME" &
