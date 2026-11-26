#!/bin/bash
source ~/tiv/venv/bin/activate
cd "$(dirname "$(readlink -f "$0")")"   # run from the code/ folder
for i in 0 1 2; do
  OMP_NUM_THREADS=1 python real_data_tiv.py profile $i 3 > profile_$i.log 2>&1 &
done
wait
grep -h '\[profile\]\|Error\|Traceback' profile_*.log
