@echo off
rem mini-E1b job (Task Scheduler "Topic22_miniE1b"); chạy lại đúng lệnh này là tiếp tục từ runs.csv
set PYTHONIOENCODING=utf-8
cd /d "D:\PhD Program\02. Working\22_Millijoule_Uncertainty"
"C:\Users\Admin\AppData\Local\Programs\Python\Python311\python.exe" code\e1b_campaign.py --port COM10 --out P2/e1b --seed 23 --r-ohm 33.4 --v-load 4.70 >> P2\e1b\job_stdout.log 2>&1
echo exit %ERRORLEVEL% %DATE% %TIME% >> P2\e1b\job_stdout.log
