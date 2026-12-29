@echo off
rem bench_gpu.bat: the GPU checks and the GPU methods' contact benchmarks
rem (#74 to #76), from the repository's root after building:
rem
rem   bench_gpu.bat            every GPU method in every contact scene
rem   bench_gpu.bat 16         GPU PBD only (17 Mass Spring, 18 Implicit Euler, 19 Explicit Euler, 20 Semi-implicit Euler, 21 Midpoint, 22 RK4, 23 IMEX, 24 XPBD, 25 SBD, 26 PD, 27 VBD, 28 AVBD, 29 Corotated FEM, 30 Meshless FEM, 31 Meshless Cloth)
rem   bench_gpu.bat 16 5       GPU PBD in scene 5 only
rem   bench_gpu.bat "17 18 19" "3 5"   several methods and scenes: each list in quotes
rem   bench_gpu.bat "16 24" "4 5" "--gpu-broad-phase hash"   with more of the app's options
rem                            (the box hash instead of the BVH, #40), in quotes
rem   bench_gpu.bat "16 18" "4 5" "--gpu-bounds off"   without the displacement bounds (#95)
rem
rem Writes everything to gpu_bench.md (and shows it as it goes).
setlocal enabledelayedexpansion
cd /d "%~dp0"
set OUT=gpu_bench.md
set METHODS=%~1
if "%METHODS%"=="" set METHODS=16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31
set SCENES=%~2
if "%SCENES%"=="" set SCENES=1 2 3 4 5
set OPTIONS=%~3

echo # GPU checks and benchmarks> %OUT%
echo.>> %OUT%
echo ## OpenCloth_GpuChecks>> %OUT%
echo.>> %OUT%
echo ```>> %OUT%
bin\OpenCloth_GpuChecks.exe >> %OUT% 2>&1
echo ```>> %OUT%

for %%m in (%METHODS%) do (
	for %%s in (%SCENES%) do (
		echo.>> %OUT%
		echo ## method %%m, scene %%s>> %OUT%
		echo.>> %OUT%
		echo method %%m, scene %%s ...
		bin\OpenCloth_App.exe --method %%m --scene %%s --gpu-bench %OPTIONS% >> %OUT% 2>&1
	)
)
type %OUT%
echo.
echo Saved in %OUT%
endlocal
