@echo off
conda activate doms & ^
python C:\Rwd\DO-MS-2.1.0\pipeline\processing_edited_250225.py ^
    "%CURDIR%report.parquet" ^
    -r "%CURDIR%" ^
    --dinosaur-location "C:\Rwd\DO-MS-2.1.0\Dinosaur-1.2.0.free.jar" ^
    --raw-parser-location "C:\Rwd\DO-MS-2.1.0\ThermoRawFileParser1.4.5\ThermoRawFileParser.exe"