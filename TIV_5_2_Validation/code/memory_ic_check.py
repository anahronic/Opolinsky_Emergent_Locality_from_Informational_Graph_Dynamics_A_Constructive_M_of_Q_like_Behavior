import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from memory_qsa import solve, growth_obs
rows = []
for n in (0.0, 1.0):
    for tau in (0.3, 1.0):
        for k in (0.05, 0.3):
            for a_ini in (1e-3, 3e-3, 1e-2, 3e-2):
                s0 = solve(k, 0.0, 2.0, n, tau, 2.0, 'static', a_ini=a_ini)
                ss = solve(k, 0.01, 2.0, n, tau, 2.0, 'static', a_ini=a_ini)
                st = solve(k, 0.01, 2.0, n, tau, 2.0, 'telegraph', a_ini=a_ini)
                d0, _ = growth_obs(s0, 0); dS, _ = growth_obs(ss, 0); dT, _ = growth_obs(st, 0)
                rows.append(dict(n=n, tau=tau, k=k, a_ini=a_ini, dP_MG=(dS/d0)**2-1, dP_mem=(dT/dS)**2-1))
                print(f'n={n:.0f} tau={tau} k={k} a_ini={a_ini:.0e}: MG dP={100*((dS/d0)**2-1):+.3f}%  memory dP={100*((dT/dS)**2-1):+.4f}%')
json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_memory_ic_sensitivity.json'), 'w'), indent=1)
