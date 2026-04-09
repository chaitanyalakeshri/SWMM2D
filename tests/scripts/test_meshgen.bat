@echo off
setlocal enabledelayedexpansion
REM ============================================================
REM  test_meshgen.bat — End-to-end test of SWMM2D mesh generation
REM
REM  Tests the custom Delaunay mesher (Bowyer-Watson + CDT +
REM  Ruppert's refinement) using the London DEM and polygon.
REM ============================================================

set "SCRIPT_DIR=%~dp0"
set "PROJECT_ROOT=%SCRIPT_DIR%..\.."
set "DATA_DIR=%PROJECT_ROOT%\tests\data"
set "DEM_DIR=%DATA_DIR%\geodata\dem"
set "AOI_DIR=%DATA_DIR%\geodata\aoi"
set "OUT_DIR=%DATA_DIR%\geodata"
set "BUILD_DIR=%PROJECT_ROOT%\build\Release"
set "EXE=%BUILD_DIR%\runswmm.exe"
set PASS=0
set FAIL=0

REM Check executable exists
if not exist "%EXE%" (
    echo ERROR: %EXE% not found. Build the project first.
    echo   cmake --build build --config Release
    exit /b 1
)

echo ============================================================
echo  SWMM2D Mesh Generation Tests
echo ============================================================
echo.

REM ------------------------------------------------------------------
REM  Test 1: Default parameters (medium mesh)
REM ------------------------------------------------------------------
echo --- Test 1: Default parameters ---
"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_default.msh" --area-min 25 --area-max 500 --height-tol 2.0 -v
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Default mesh generated successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Default mesh generation failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 2: Fine mesh (small area, tight height tolerance)
REM ------------------------------------------------------------------
echo --- Test 2: Fine mesh (area 10-100, height-tol 1.0) ---
"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_fine.msh" --area-min 10 --area-max 100 --height-tol 1.0 -v
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Fine mesh generated successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Fine mesh generation failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 3: Coarse mesh (large area, relaxed tolerance)
REM ------------------------------------------------------------------
echo --- Test 3: Coarse mesh (area 100-5000, height-tol 5.0) ---
"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_coarse.msh" --area-min 100 --area-max 5000 --height-tol 5.0 -v
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Coarse mesh generated successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Coarse mesh generation failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 4: Custom growth rates
REM ------------------------------------------------------------------
echo --- Test 4: Custom growth rates (tight=0.10, relax=0.40) ---
"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_growth.msh" --area-min 25 --area-max 2500 --height-tol 2.0 --growth-tight 0.10 --growth-relax 0.40 -v
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Custom growth mesh generated successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Custom growth mesh generation failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 5: Wall boundary condition
REM ------------------------------------------------------------------
echo --- Test 5: Wall boundary condition ---
"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_wall.msh" --area-min 25 --area-max 2500 --bc wall -v
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Wall BC mesh generated successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Wall BC mesh generation failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 6: Mesh to Shapefile conversion (all meshes)
REM ------------------------------------------------------------------
echo --- Test 6: Mesh to Shapefile conversions ---
set SHP_PASS=0
set SHP_FAIL=0
call :convert_shp mesh_default
call :convert_shp mesh_fine
call :convert_shp mesh_coarse
call :convert_shp mesh_growth
call :convert_shp mesh_wall
if !SHP_FAIL! EQU 0 (
    echo     PASS: All 5 shapefile conversions successful.
    set /a PASS+=1
) else (
    echo     FAIL: !SHP_FAIL! of 5 shapefile conversions failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 7: Quiet mode (no output)
REM ------------------------------------------------------------------
:test7
echo --- Test 7: Quiet mode ---
"%EXE%" --meshgen --dem "%DEM_DIR%\LondonDEM.tif" --polygon "%AOI_DIR%\MeshPolygon.shp" -o "%OUT_DIR%\mesh_quiet.msh" -q
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Quiet mode mesh generated successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Quiet mode mesh generation failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Test 8: Help text (should exit 0)
REM ------------------------------------------------------------------
echo --- Test 8: Help text ---
"%EXE%" --meshgen --help >nul 2>&1
if !ERRORLEVEL! EQU 0 (
    echo     PASS: Help text printed successfully.
    set /a PASS+=1
) else (
    echo     FAIL: Help text failed.
    set /a FAIL+=1
)
echo.

REM ------------------------------------------------------------------
REM  Summary
REM ------------------------------------------------------------------
echo ============================================================
echo  Results: !PASS! passed, !FAIL! failed (out of 8 tests)
echo ============================================================

if !FAIL! GTR 0 (
    echo  STATUS: SOME TESTS FAILED
) else (
    echo  STATUS: ALL TESTS PASSED
)
echo.
pause
endlocal
exit /b 0

REM ---- Subroutine: convert a .msh to .shp ----
:convert_shp
if not exist "%OUT_DIR%\%~1.msh" (
    echo     SKIP: %~1.msh not found
    set /a SHP_FAIL+=1
    exit /b
)
"%EXE%" --mesh2shp "%OUT_DIR%\%~1.msh" -o "%OUT_DIR%\%~1.shp" --crs-from "%AOI_DIR%\MeshPolygon.shp"
if !ERRORLEVEL! EQU 0 (
    echo     PASS: %~1.msh -^> %~1.shp
    set /a SHP_PASS+=1
) else (
    echo     FAIL: %~1.msh -^> %~1.shp
    set /a SHP_FAIL+=1
)
exit /b
