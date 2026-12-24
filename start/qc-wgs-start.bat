@echo off
rem qc-wgs Start for Windows: double-click. Runs qc-wgs-start.ps1 next to this file.
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0qc-wgs-start.ps1" %*
