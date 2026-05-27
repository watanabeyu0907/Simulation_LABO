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

	set "cname=!org_name!/results/csv/!casename!Nx!nx!Ny!ny!dT!dT!"
	set "dname=!org_name!/results/png/mov_alpha_fluid/!casename!Nx!nx!Ny!ny!dT!dT!"


	REM set "cname=Arithmetic/results/csv/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"
	REM set "dname=Arithmetic/results/png/mov_alphaf/!casename!Nx!nx!Ny!ny!dT!dT!rpm%%r"



    mkdir "!dname!" 2>nul

    echo ==== Processing rpm=%%r ====

    REM 0から100までの画像を生成
    for /l %%i in (0,1,1000) do (
        set /A nn=%%i+0
        set nn=00000!nn!
        set nn=!nn:~-6,6!

        gnuplot -e "file01='!cname!/%aname%'; nn=%%i; rpm=%%r; nx='!nx!'; ny='!ny!'; dT='!dT!'; aname='%aname%'; org_name='!org_name!'; casename='!casename!"' !gname!.plt

        platex %aname%!nn!.tex
        dvips %aname%!nn!.dvi -o %aname%!nn!.eps
        magick convert -define eps:use-cropbox=false -density 400 -units PixelsPerInch -alpha off %aname%!nn!.eps %aname%!nn!.png

        del *.aux *.log *.dvi *-inc.eps
        del %aname%!nn!.tex
        del %aname%!nn!.eps

        move %aname%!nn!.png !dname!
        set "last_nn=!nn!"
    )

    REM 最後のフレームを開く
    REM start "" "!dname!\%aname%!last_nn!.png"

)

popd
pause