#!/bin/bash
source ~/tiv/venv/bin/activate
export PYTHONPATH=$HOME/tiv/MGCAMB2
cd "$(dirname "$(readlink -f "$0")")"   # run from the code/ folder
TIV_N0=-0.02 OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.001 smooth0.02 > prof_smooth0.02.log 2>&1 &
TIV_N0=-0.1 OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.001 smooth0.1 > prof_smooth0.1.log 2>&1 &
for c in late_b0.1_eta0 late_b0.1_eta=b2 late_b0.05_eta0; do
  TIV_GRTRANS=0.001 OMP_NUM_THREADS=1 python forecast_competitors.py $c > fc3_$c.log 2>&1 &
done
wait
grep -h "camb module\|beta_I=\|LCDM:" prof_smooth*.log; grep -h 'chi2(fiducial' fc3_*.log; grep -h Traceback -A4 prof_smooth*.log fc3_*.log | head -20
