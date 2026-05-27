export OMP_NUM_THREADS=64
export KMP_AFFINITY=balanced

# rpm‚ð20‚©‚ç100‚Ü‚Å20‚Ý‚ÅŽÀs
for rpm in 150 330 220 240 260 280 300; do
    echo "=== Running case rpm=${rpm} ==="
    numactl --cpunodebind=0-3 --membind=0-3 \
        ./main_bdi_cls_vof_01.out -s set_bdi_cls_vof_rpm${rpm}.csv \
        > log_Nx256_rpm${rpm}.out 2>&1
done

echo "=== All runs finished ==="
