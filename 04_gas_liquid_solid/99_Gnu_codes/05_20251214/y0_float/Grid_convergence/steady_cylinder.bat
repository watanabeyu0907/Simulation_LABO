setlocal enabledelayedexpansion
set "fname=%~n0"
set "basedir=%~dp0"
set "gname=%~dp0%~n0"

pushd "%basedir%"

set "fname=%~n0_grid_convergence"
set "basedir=%~dp0"
set "gname=%~dp0%~n0"
pushd "%basedir%"
REM cd ..\..\..
REM mkdir "!dname!"

gnuplot -e "file00='%fname%';" !gname!.plt
platex %fname%.tex
dvips %fname%.dvi -o %fname%.eps
convert2 -define eps:use-cropbox=false -density 600 -units PixelsPerInch -alpha off %fname%.eps %fname%.png

del *.aux *.log *.dvi *-inc.eps
del %fname%.tex
del %fname%.eps

REM move %fname%.eps %dname%
REM move %fname%.png %dname%

REM start "" "%dname%/%fname%.png"
popd

pause

