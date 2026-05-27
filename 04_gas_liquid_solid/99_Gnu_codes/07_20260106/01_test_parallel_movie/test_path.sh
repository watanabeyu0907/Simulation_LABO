#!/usr/bin/env bash
set -euo pipefail
# --- script info (batchの %~n0, %~dp0 相当) ---
fname="$(basename "$0")"
fname="${fname%.*}"
basedir="$(cd "$(dirname "$0")" && pwd)"
gname="${basedir}/${fname}"
prefix="$(cd "${basedir}/../../.." && pwd)"
N="mgbicg"
rpm=0

cd "$prefix"
source "${basedir}/config.txt"

casename="Hysing_Case2_${N}_level_2_"
cname="${org_name}/results/csv/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
dname="${org_name}/results/png/mov_divergence/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
echo "[DEBUG] org_name = $org_name"
echo "[DEBUG] prefix = $prefix"
cat -A "${basedir}/config.txt"


echo "[DEBUG] cname = $cname"
echo "[DEBUG] aname = $aname"
echo "[DEBUG] dname = $dname"
