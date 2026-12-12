REM @echo off

REM Chrono Directories
@set csource=G:\Repositories\Libs\ChronoLibs\ChronoLib9b_anyCPU\ChronoSource
@set csrc=%csource%\src
@set ccmake=%csource%\cmake

REM DSPH Directories
@set dsource=ChronoSource
@set dcmake=%dsource%\cmake
@set dsrc=%dsource%\src

rd /s /q %dsource%
md %dsource%
md %dcmake%
md %dsrc%

REM ---------------------------------------------------------------------
REM ------------------------ CMAKE --------------------------------------
REM ---------------------------------------------------------------------
REM ChronoSource/cmake
copy %ccmake%\chrono-config.cmake.in %dcmake%\
@if not "%ERRORLEVEL%" == "0" goto fail


REM ---------------------------------------------------------------------
REM ------------------------ SOURCE -------------------------------------
REM ---------------------------------------------------------------------
REM ChronoSource/src
copy %csrc%\CMakeLists.txt %dsrc%\CMakeLists.txt
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono
@set subpath=chrono
md %dsrc%\%subpath%
copy %csrc%\%subpath%\CMakeLists.txt %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono/core
@set subpath=chrono\core
md %dsrc%\%subpath%
copy %csrc%\%subpath%\ChQuaternion.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono/fea
@set subpath=chrono\fea
md %dsrc%\%subpath%
copy %csrc%\%subpath%\ChBeamSectionEuler.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChElementBeamEuler.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
REM copy %csrc%\%subpath%\ChContactSurfaceMesh.cpp %dsrc%\%subpath%\
REM @if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChMesh.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChMesh.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChNodeFEAbase.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkNodeFrame.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkNodeHinge.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkNodeHinge.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkNodeRotFrame.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkNodeRotFrame.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono/geometry
@set subpath=chrono\geometry
md %dsrc%\%subpath%
copy %csrc%\%subpath%\ChTriangleMeshConnected.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono/physics
@set subpath=chrono\physics
md %dsrc%\%subpath%
copy %csrc%\%subpath%\ChLinkCoulombDamping.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkCoulombDamping.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkLock.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkLock.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkLockPulley.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinksAll.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChLinkTSDA.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChContactMaterial.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChContactMaterial.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChContactMaterialNSC.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChContactMaterialSMC.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail
copy %csrc%\%subpath%\ChSystem.cpp %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono/serialization
@set subpath=chrono\serialization
md %dsrc%\%subpath%
copy %csrc%\%subpath%\ChArchive.h %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

REM ChronoSource/src/chrono_models/robot
@set subpath=chrono_models\robot
md %dsrc%\%subpath%
copy %csrc%\%subpath%\CMakeLists.txt %dsrc%\%subpath%\
@if not "%ERRORLEVEL%" == "0" goto fail

:success
echo All done
goto end

:fail
echo Execution aborted.

:end
pause
