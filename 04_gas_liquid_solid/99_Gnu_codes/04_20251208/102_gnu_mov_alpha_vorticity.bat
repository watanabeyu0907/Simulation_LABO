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



cd ../..
for %%r in (0) do (

	set "cname=!org_name!/results/csv/!casename!mu!mu!Nx!nx!Ny!ny!dT!dT!"
	set "dname=!org_name!/results/png/mov_vorticity/!casename!mu!mu!Nx!nx!Ny!ny!dT!dT!"


	REM set "cname=Arithmetic/results/csv/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"
	REM set "dname=Arithmetic/results/png/mov_alphaf/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"

    mkdir "!dname!" 2>nul


    for /l %%i in (0,1,27) do (
        set /A nn=%%i+0
        set nn=00000!nn!
        set nn=!nn:~-6,6!

        gnuplot -e "file01='!cname!/%aname%'; nn=%%i; rpm=%%r; mu='!mu!'; nx='!nx!'; ny='!ny!'; dT='!dT!'; aname='%aname%'; org_name='!org_name!'; casename='!casename!"' !gname!.plt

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
ffmpeg -y -framerate 3 -r 3 -i %aname%%%05d0.png -vcodec libx264 -pix_fmt yuv420p -vf scale=-1:720 -an %aname%.mp4


popd
pause


REM "04_20251208/arithmetic/ice_float2/results/csv/Waterentry_Nx64Ny64dT1.00e-04/test2d_000s_stat.csv"
REM "04_20251208\arithmetic\ice_float2\results\csv\Waterentry_mu1.00e-01Nx64Ny64dT1.00e-04\test2d_000s_stat.csv"
REM "\\wsl.localhost\Ubuntu\home\yu_watanabe\Documents\c_simulation\04_gas_liquid_solid\99_Gnu_codes\04_20251208\102_gnu_mov_alpha_vorticity.plt" line 146: warning: Can't read data file