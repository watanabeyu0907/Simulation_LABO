#!/bin/bash
set -eux

aname='jcfd39_2_010s'
dname='png'
fname="$(basename "$0" .sh)"
prefix="$(dirname "$(dirname "$(realpath "$0")")")" # どこからでも実行できるように. シンボリックリンクが挟まる場合にも対応できるように realpath を使う
cd "$prefix"

mkdir -p "$dname"

generate_single_png() {
	local nn
	nn="$(printf "%06d\n" "$1")"
	gnuplot -e "file00='${fname}'; file01='${aname}_'; nn=$1" scripts/"$fname".gp
	platex "$aname"_"$nn".tex
	dvips "$aname"_"$nn".dvi -o "$aname"_"$nn".eps
	convert -define eps:use-cropbox=false -density 600 -units PixelsPerInch -alpha off "$aname"_"$nn".eps "$dname"/"$aname"_"$nn".png
	rm "$aname"_"$nn".aux "$aname"_"$nn".log "$aname"_"$nn".dvi "$aname"_"$nn"-inc.eps
	rm "$aname"_"$nn".tex
	rm "$aname"_"$nn".eps
}

. /usr/bin/env_parallel.bash
seq 0 1 199 | env_parallel generate_single_png
# generate_single_png 199

cd "$dname"
#ffmpeg -y -framerate 20 -r 20 -i "$aname"_%06d.png -pix_fmt yuv420p -an "$aname".mp4
cd --
