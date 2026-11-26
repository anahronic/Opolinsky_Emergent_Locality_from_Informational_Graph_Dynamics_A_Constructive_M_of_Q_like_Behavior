"""Extend smooth-onset profile to larger beta_I to locate the 2-sigma upper limit."""
import os, sys, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import real_data_profile_fast as P
N0 = float(os.environ['TIV_N0']); TAG = os.environ['TAG']
m0 = P.make(0.0, 0.0, 0.0); Hm = P.hessian(m0, P.th0); Hinv = np.linalg.inv(Hm)
rows = []
for b in [float(x) for x in os.environ['BETAS'].split(',')]:
    m = P.make(b*b, 0.0, N0)
    g = P.grad(m, P.th0); d = -Hinv @ g
    c1, br = P.chi2(m, P.th0 + d)
    g2 = P.grad(m, P.th0 + d); d2 = d - Hinv @ g2
    c2, br2 = P.chi2(m, P.th0 + d2)
    if c2 < c1: c1, br, d = c2, br2, d2
    rows.append(dict(beta2=b*b, eta=0.0, n=N0, chi2_prof=c1, th=(P.th0 + d).tolist(), breakdown=br))
    print(f'beta_I={b:.3f} n={N0}: chi2_prof={c1:.2f}', flush=True)
json.dump(rows, open(f'results_profile_extend_{TAG}.json', 'w'), indent=1)
