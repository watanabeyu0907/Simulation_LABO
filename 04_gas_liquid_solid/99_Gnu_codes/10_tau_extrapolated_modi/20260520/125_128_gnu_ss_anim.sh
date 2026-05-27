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
	# gnuplot -e "file01='${cname}/${aname}'; nn=${1}; lx='!lx!'; ly='!ly!'; ro1='!ro1!'; ro2='!ro2!'; mu1='!mu1!'; mu2='!mu2!'; gg='!gg!'; nx='!nx!'; ny='!ny!'; cT='!cT!'; dT='!dT!'; rpm='!rpm!'; Dp='!Dp!'; ro_p='!ro_p!'; aname='%aname%'; org_name='!org_name!'; casename='!casename!'" "${gname}.plt"
	
	gnuplot -e "file01='${cname}/${aname}'; nn=${1}; lx='${lx}'; ly='${ly}'; ro1='${ro1}'; ro2='${ro2}'; mu1='${mu1}'; mu2='${mu2}'; gg='${gg}'; nx='${nx}'; ny='${ny}'; cT='${cT}'; dT='${dT}'; rpm='${rpm}'; Dp='${Dp}'; ro_p='${ro_p}'; aname='${aname}'; org_name='${org_name}'; casename='${casename}'" "${gname}.plt"
	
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


cname="${prefix}/${org_name}/results/csv/${casename}mu${mu1}Nx${nx}Ny${ny}dT${dT}"
dname="${prefix}/${org_name}/results/png/mov_ss_anim/${casename}mu${mu1}Nx${nx}Ny${ny}dT${dT}"

mkdir -p "$dname"

. /usr/bin/env_parallel.bash
# seq "${start_step}" "${step_interval}" "${end_step}" | env_parallel generate_single_png

seq 16 "${step_interval}" 26 | env_parallel generate_single_png

# generate_single_png 199
cd "$dname"

ffmpeg -y -framerate "${mov_fps}" -i "${aname}%06d.png" \
-vf "scale=trunc(iw/2)*2:trunc(ih/2)*2" \
-c:v libx264 -pix_fmt yuv420p -r "${mov_fps}" -an "${aname}.mp4"
