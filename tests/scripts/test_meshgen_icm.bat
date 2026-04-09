@echo off
setlocal enabledelayedexpansion
REM ============================================================
REM  test_meshgen_icm.bat — ICM-match mesh generation test
REM
REM  Generates a mesh using settings matching the ICM reference:
REM    Area: 149.5 ha London polygon
REM    Max triangle area: 50 m^2
REM    Min element area: 5 m^2
REM    Terrain-sensitive meshing with height variation 1.0 m
REM
REM  ICM generates this mesh in 5-10 seconds.
REM  Our target: < 30 seconds.
REM ============================================================

set "SCRIPT_DIR=%~dp0"
set "PROJECT_ROOT=%SCRIPT_DIR%..\.."
set "DATA_DIR=%PROJECT_ROOT%\tests\data"
set "DEM_DIR=%DATA_DIR%\geodata\dem"
set "AOI_DIR=%DATA_DIR%\geodata\aoi"
set "OUT_DIR=%DATA_DIR%\geodata"
set "BUILD_DIR=%PROJECT_ROOT%\build\Release"
set "EXE=%BUILD_DIR%\runswmm.exe"

REM Check executable exists
if not exist "%EXE%" (
    echo ERROR: %EXE% not found. Build the project first.
    echo   cmake --build build --config Release
    exit /b 1
)

echo ============================================================
echo  ICM-Match Mesh Generation Test
echo ============================================================
echo.
echo  Settings:
echo    Area min:    5 m^2
echo    Area max:    50 m^2
echo    Height tol:  1.0 m
echo    Growth:      tight=0.15, relax=0.50 (defaults)
echo.

REM ------------------------------------------------------------------
REM  Test 1: ICM-match mesh generation
REM ------------------------------------------------------------------
echo --- Test 1: ICM-match mesh generation ---
echo Started: %TIME%

"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_icm_match.msh" --area-min 5 --area-max 50 --height-tol 1.0 -v

set "EXIT_CODE=!ERRORLEVEL!"
echo Finished: %TIME%

if !EXIT_CODE! NEQ 0 (
    echo     FAIL: ICM-match mesh generation failed [exit code !EXIT_CODE!].
    goto :done
)
echo     PASS: ICM-match mesh generated successfully.
echo.

REM ------------------------------------------------------------------
REM  Test 2: Convert to Shapefile for QGIS inspection
REM ------------------------------------------------------------------
echo --- Test 2: Convert to Shapefile ---
if exist "%OUT_DIR%\mesh_icm_match.msh" (
    "%EXE%" --mesh2shp "%OUT_DIR%\mesh_icm_match.msh" -o "%OUT_DIR%\mesh_icm_match.shp" --crs-from "%AOI_DIR%\MeshPolygon.shp"
    if !ERRORLEVEL! EQU 0 (
        echo     PASS: mesh_icm_match.msh -^> mesh_icm_match.shp
    ) else (
        echo     FAIL: Shapefile conversion failed.
    )
) else (
    echo     SKIP: mesh_icm_match.msh not found
)
echo.

:done
echo ============================================================
echo  Test complete. Check mesh_icm_match.shp in QGIS.
echo ============================================================
echo.
pause
endlocal
exit /b 0
