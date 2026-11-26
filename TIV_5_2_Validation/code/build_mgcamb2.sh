#!/bin/bash
set -e
SCRIPT_DIR="$(dirname "$(readlink -f "$0")")"
cd ~/tiv
rm -rf MGCAMB2 && cp -r MGCAMB MGCAMB2
cd MGCAMB2
cp fortran/mgcamb.f90.orig fortran/mgcamb.f90
python3 "$SCRIPT_DIR/patch_mgcamb_tiv.py" fortran/mgcamb.f90
source ~/tiv/venv/bin/activate
cd fortran && make clean >/dev/null 2>&1 || true; cd ..
python setup.py make 2>&1 | tail -3 || true
ls -la camb/*.so
cd /tmp && PYTHONPATH=~/tiv/MGCAMB2 python -c "import camb; print(camb.__file__)"
