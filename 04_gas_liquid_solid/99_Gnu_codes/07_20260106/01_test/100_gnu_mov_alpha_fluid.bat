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



cd ../../..

for %%N in (bicg) do (
    REM set "nn=%%N"
    REM set /A nx=10*nn	
    REM set /A ny=13*nn
	set "rpm=0"
	set "casename=Hysing_Case1_%%N_"
	
	set "cname=!org_name!/results/csv/!casename!mu!mu!Nx!nx!Ny!ny!dT!dT!"
	set "dname=!org_name!/results/png/mov_alpha_fluid/!casename!mu!mu!Nx!nx!Ny!ny!dT!dT!"


	REM set "cname=Arithmetic/results/csv/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"
	REM set "dname=Arithmetic/results/png/mov_alphaf/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"

    mkdir "!dname!" 2>nul


    for /l %%i in (300,-10,0) do (
        set /A nn=%%i+0
        set nn=00000!nn!
        set nn=!nn:~-6,6!

        REM REM gnuplot -e "file01='!cname!/!aname!'; nn=%%i; rpm='!rpm!'; mu='!mu!'; nx='!nx!'; ny='!ny!'; dT='!dT!'; aname='%aname%'; org_name='!org_name!'; casename='!casename!'" !gname!.plt

        REM REM platex %aname%!nn!.tex
        REM REM dvips %aname%!nn!.dvi -o %aname%!nn!.eps
        REM REM magick convert -define eps:use-cropbox=false -density 400 -units PixelsPerInch -alpha off %aname%!nn!.eps %aname%!nn!.png

        REM REM del *.aux *.log *.dvi *-inc.eps
        REM REM del %aname%!nn!.tex
        REM REM del %aname%!nn!.eps

		REM REM move "%aname%!nn!.png" "!dname!\"
        REM REM set "last_nn=!nn!"
    )
    REM start "" "!dname!\%aname%!last_nn!.png"
)
cd /d "!dname!"
ffmpeg -y -framerate 10 -r 10 -i %aname%%%05d0.png -vcodec libx264 -pix_fmt yuv420p -vf scale=-1:720 -an %aname%.mp4


popd
pause

