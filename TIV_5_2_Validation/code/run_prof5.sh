#!/bin/bash
source ~/tiv/venv/bin/activate
export PYTHONPATH=$HOME/tiv/MGCAMB2
cd "$(dirname "$(readlink -f "$0")")"   # run from the code/ folder
TIV_N0=-0.02 TAG=s002 BETAS=0.25,0.3,0.4 OMP_NUM_THREADS=1 python prof5_extend.py > prof5_s002.log 2>&1 &
TIV_N0=1.0 TAG=n1 BETAS=0.7,1.0,1.4 OMP_NUM_THREADS=1 python prof5_extend.py > prof5_n1.log 2>&1 &
wait
grep -h beta_I prof5_*.log; grep -h Traceback -A5 prof5_*.log | head
