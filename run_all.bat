@echo off
setlocal

set EXE=ising.exe
set PY=python

%EXE% --L 16 --maxMCS 5000  --st 200 --therm 2000 --Tmin 1.5 --Tmax 3.0 --dT 0.05 --no-plot
%EXE% --L 16 --maxMCS 10000 --st 200 --therm 2000 --Tmin 1.5 --Tmax 3.0 --dT 0.05 --no-plot
%EXE% --L 16 --maxMCS 15000 --st 200 --therm 2000 --Tmin 1.5 --Tmax 3.0 --dT 0.05 --no-plot
%EXE% --L 16 --maxMCS 20000 --st 200 --therm 2000 --Tmin 1.5 --Tmax 3.0 --dT 0.05 --no-plot

%EXE% --L 32 --maxMCS 20000 --st 200 --therm 2000 --Tmin 1.5 --Tmax 3.0 --dT 0.05 --no-plot
%EXE% --L 64 --maxMCS 20000 --st 200 --therm 2000 --Tmin 1.5 --Tmax 3.0 --dT 0.05 --no-plot

%EXE% --L 16 --maxMCS 20000 --st 200 --therm 2000 --Tmin 2.269185 --Tmax 2.269185 --dT 0.05 --tag tc --no-plot

for %%L in (16 32 64) do (
    %EXE% --L %%L --maxMCS 20000 --st 200 --therm 2000 --Tmin 1.8  --Tmax 2.5  --dT 0.1   --tag b1 --no-plot
    %EXE% --L %%L --maxMCS 20000 --st 200 --therm 2000 --Tmin 2.2  --Tmax 2.35 --dT 0.01  --tag b2 --no-plot
    %EXE% --L %%L --maxMCS 20000 --st 200 --therm 2000 --Tmin 2.25 --Tmax 2.30 --dT 0.005 --tag b3 --no-plot
)

%PY% plot_graphs.py
pause
