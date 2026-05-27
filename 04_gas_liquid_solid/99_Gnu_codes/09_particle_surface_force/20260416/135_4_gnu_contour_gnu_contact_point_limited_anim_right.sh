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
	gnuplot -e "file01='${cname}/${aname}'; nn=${1}; rpm='${rpm}'; mu='${mu}'; si='${si}'; nx='${nx}'; ny='${ny}'; dT='${dT}'; aname='${aname}'; org_name='${org_name}'; casename='${casename}'" "${gname}.plt"
	platex "$aname""$nn".tex
	dvips "$aname""$nn".dvi -o "$aname""$nn".eps
	convert -define eps:use-cropbox=false -density 600 -units PixelsPerInch -alpha off "$aname""$nn".eps "$dname"/"$aname""$nn".png
	rm "$aname""$nn".aux "$aname""$nn".log "$aname""$nn".dvi "$aname""$nn"-inc.eps
	rm "$aname""$nn".tex
	rm "$aname""$nn".eps

}


run_for_config() {
    local config_file="$1"
    local oldpwd="$PWD"

    source "${basedir}/${config_file}"

    cname="${prefix}/${org_name}/results/csv/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
    dname="${prefix}/${org_name}/results/png/mov_alphat_Fsurf_vector_right_limited/${casename}mu${mu}Nx${nx}Ny${ny}dT${dT}"
    mkdir -p "$dname"

    . /usr/bin/env_parallel.bash
    seq "${start_step}" "${step_interval}" "${end_step}" | env_parallel generate_single_png

    cd "$dname"
    ffmpeg -y -framerate "${mov_fps}" -i "${aname}%06d.png" \
        -vf "scale=trunc(iw/2)*2:trunc(ih/2)*2" \
        -c:v libx264 -pix_fmt yuv420p -r "${mov_fps}" -an "${aname}rightlimited.mp4"
	cd "$oldpwd"
}

fname="$(basename "$0")"
fname="${fname%.*}"
basedir="$(cd "$(dirname "$0")" && pwd)"
gname="${basedir}/${fname}"
prefix="$(cd "${basedir}/../../.." && pwd)"
rpm=0

cd "$prefix"

for cfg in config1.txt config3.txt; do
    run_for_config "$cfg"
done