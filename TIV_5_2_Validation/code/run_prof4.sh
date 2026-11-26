#!/bin/bash
source ~/tiv/venv/bin/activate
export PYTHONPATH=$HOME/tiv/MGCAMB2
cd "$(dirname "$(readlink -f "$0")")"   # run from the code/ folder
TIV_N0=-0.02 OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.001 smooth0.02 > prof_smooth0.02.log 2>&1 &
TIV_N0=-0.1 OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.001 smooth0.1 > prof_smooth0.1.log 2>&1 &
TIV_GRID=n1 OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.001 n1 > prof_n1.log 2>&1 &
wait
grep -h "camb module\|beta_I=\|LCDM:" prof_smooth*.log prof_n1.log; grep -h Traceback -A4 prof_*.log | head -20
