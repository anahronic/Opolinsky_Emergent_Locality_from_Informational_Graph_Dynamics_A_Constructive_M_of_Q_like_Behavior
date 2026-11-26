#!/bin/bash
source ~/tiv/venv/bin/activate
cd "$(dirname "$(readlink -f "$0")")"   # run from the code/ folder
OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.01 gt0.01 > prof_gt0.01.log 2>&1 &
OMP_NUM_THREADS=1 python real_data_profile_fast.py 0.001 gt0.001 > prof_gt0.001.log 2>&1 &
for c in n0_b0.1_eta0 n0_b0.1_eta=b2 n0_b0.05_eta0; do
  TIV_GRTRANS=0.01 OMP_NUM_THREADS=1 python forecast_competitors.py $c > fc2_$c.log 2>&1 &
done
wait
grep -h "beta_I=\|LCDM:" prof_gt*.log; grep -h 'chi2(fiducial' fc2_*.log; grep -h Traceback -A4 prof_gt*.log fc2_*.log | head -20
