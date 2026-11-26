#!/bin/bash
source ~/tiv/venv/bin/activate
cd "$(dirname "$(readlink -f "$0")")"   # run from the code/ folder
for c in n0_b0.05_eta0 n0_b0.05_eta=b2 n0_b0.07_eta0 n1_b0.3_eta0 n1_b0.5_eta0; do
  OMP_NUM_THREADS=1 python forecast_competitors.py $c > fc_$c.log 2>&1 &
done
wait
grep -h 'chi2(fiducial' fc_*.log; grep -h Traceback -A3 fc_*.log | head
