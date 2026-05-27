setlocal enabledelayedexpansion
set "fname=%~n0"
set "basedir=%~dp0"
set "gname=%~dp0%~n0"
pushd "%basedir%"
set "config_file=config.txt"
if not exist "%config_file%" (
    echo [ERROR] cannot find config.txt
    pause
    exit /b
)
for /f "usebackq tokens=1,2 delims== " %%A in ("%config_file%") do (
    set "%%A=%%B"
)
set "cname=!org_name!/results/csv"
set "dname=!org_name!/results/png/statistics/!casename!mu!mu1!Nx!nx!Ny!ny!dT!dT!"


cd ../../..
mkdir "!dname!"
gnuplot -e "file00='%fname%'; file01='!cname!'; lx='!lx!'; ly='!ly!'; ro1='!ro1!'; ro2='!ro2!'; mu1='!mu1!'; mu2='!mu2!'; gg='!gg!'; nx='!nx!'; ny='!ny!'; cT='!cT!'; dT='!dT!'; rpm='!rpm!'; Dp='!Dp!'; ro_p='!ro_p!'; aname='%aname%'; org_name='!org_name!'; casename='!casename!';" !gname!.plt



platex %fname%.tex
dvips %fname%.dvi -o %fname%.eps
convert2 -define eps:use-cropbox=false -density 600 -units PixelsPerInch -alpha off %fname%.eps %fname%.png
del *.aux *.log *.dvi *-inc.eps
del %fname%.tex
del %fname%.eps
move %fname%.eps %dname%
move %fname%.png %dname%
REM start "" "%dname%/%fname%.png"
popd
pause

