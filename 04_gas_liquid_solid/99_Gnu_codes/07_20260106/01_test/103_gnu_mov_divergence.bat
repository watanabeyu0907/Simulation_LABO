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
REM 07_20250106/arithmetic/02_test_Hysing_Case2/results/csv/Hysing_Case2_mgbicg_level_1_mu1.00e+01Nx256Ny512dT1.00e-04/test2d_003s_000160.csv
REM 07_20250106\arithmetic\02_test_Hysing_Case2\results\csv\Hysing_Case2_mgbicg_level_1_mu1.00e+01Nx64Ny128dT1.00e-04\test2d_003s_000000.csv"
for %%N in (mgbicg) do (
    REM set "nn=%%N"
    REM set /A nx=10*nn	
    REM set /A ny=13*nn
	set "rpm=0"
	set "casename=Hysing_Case2_%%N_level_2_"
	
	set "cname=!org_name!/results/csv/!casename!mu!mu!Nx!nx!Ny!ny!dT!dT!"
	set "dname=!org_name!/results/png/mov_divergence/!casename!mu!mu!Nx!nx!Ny!ny!dT!dT!"


	REM set "cname=Arithmetic/results/csv/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"
	REM set "dname=Arithmetic/results/png/mov_alphaf/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"

    mkdir "!dname!" 2>nul


    for /l %%i in (0,10,300) do (
        set /A nn=%%i+0
        set nn=00000!nn!
        set nn=!nn:~-6,6!

        gnuplot -e "file01='!cname!/!aname!'; nn=%%i; rpm='!rpm!'; mu='!mu!'; nx='!nx!'; ny='!ny!'; dT='!dT!'; aname='%aname%'; org_name='!org_name!'; casename='!casename!'" !gname!.plt

        platex %aname%!nn!.tex
        dvips %aname%!nn!.dvi -o %aname%!nn!.eps
        magick convert -define eps:use-cropbox=false -density 400 -units PixelsPerInch -alpha off %aname%!nn!.eps %aname%!nn!.png

        del *.aux *.log *.dvi *-inc.eps
        del %aname%!nn!.tex
        del %aname%!nn!.eps

        move %aname%!nn!.png !dname!
        set "last_nn=!nn!"
    )
    REM start "" "!dname!\%aname%!last_nn!.png"
)
cd %dname%
ffmpeg -y -framerate 10 -r 10 -i %aname%%%05d0.png -vcodec libx264 -pix_fmt yuv420p -vf scale=-1:720 -an %aname%.mp4


popd
pause

