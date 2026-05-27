#!/usr/bin/env bash
set -euo pipefail
generate_single_png() {
	local nn
	nn="$(printf "%06d\n" "$1")"
	
	echo "[DEBUG] cname = $cname"
	echo "[DEBUG] aname = $aname"
	echo "[DEBUG] dname = $dname"
	echo "[DEBUG] nn = $nn"
	echo "[DEBUG] expecting CSV = ${cname}/${aname}${nn}.csv"


	# gnuplot -e "file00='${fname}'; file01='${aname}_'; nn=$1" scripts/"$fname".gp
	gnuplot -e "file01='${cname}/${aname}'; nn=${1}; rpm='${rpm}'; mu='${mu}'; nx='${nx}'; ny='${ny}'; dT='${dT}'; aname='${aname}'; org_name='${org_name}'; casename='${casename}'" "${gname}.plt"
	platex "$aname""$nn".tex
	dvips "$aname""$nn".dvi -o "$aname""$nn".eps
	convert -define eps:use-cropbox=false -density 600 -units PixelsPerInch -alpha off "$aname""$nn".eps "$dname"/"$aname""$nn".png
	rm "$aname""$nn".aux "$aname""$nn".log "$aname""$nn".dvi "$aname""$nn"-inc.eps
	rm "$aname""$nn".tex
	rm "$aname""$nn".eps

}

fname="$(basename "$0")"
fname="${fname%.*}"
basedir="$(cd "$(dirname "$0")" && pwd)"
gname="${basedir}/${fname}"
prefix="$(cd "${basedir}/../../.." && pwd)"
rpm=0

cd "$prefix"
source "${basedir}/config.txt"


cname="${prefix}/${org_name}/results/csv/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
dname="${prefix}/${org_name}/results/png/mov_vorticity_anim/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"

# cname="${org_name}/results/csv/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
# dname="${org_name}/results/png/mov_divergence/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
mkdir -p "$dname"

. /usr/bin/env_parallel.bash
seq 0 10 300 | env_parallel generate_single_png
# generate_single_png 199
cd "$dname"
#ffmpeg -y -framerate 20 -r 20 -i "$aname"_%06d.png -pix_fmt yuv420p -an "$aname".mp4

