import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from memory_qsa import solve, growth_obs
rows = []
for tau in (0.1, 0.3, 1.0, 3.0):
    for k in (0.05, 0.1, 0.3, 1.0):
        res = []
        for a_ini in (1e-3, 3e-3):
            s0 = solve(k, 0.0, 2.0, -0.02, tau, 2.0, 'static', a_ini=a_ini)
            ss = solve(k, 0.01, 2.0, -0.02, tau, 2.0, 'static', a_ini=a_ini)
            st = solve(k, 0.01, 2.0, -0.02, tau, 2.0, 'telegraph', a_ini=a_ini)
            d0, f0 = growth_obs(s0, 0.5); dS, fS = growth_obs(ss, 0.5); dT, fT = growth_obs(st, 0.5)
            res.append(((dS/d0)**2 - 1, (dT/dS)**2 - 1, dT*fT/(dS*fS) - 1))
        rows.append(dict(tau=tau, k=k, dP_MG=res[0][0], dP_mem=res[0][1], dfs8_mem=res[0][2], dP_mem_alt_ini=res[1][1]))
        print(f'late a_on=0.02 beta=0.1 tau={tau} k={k} z=0.5: MG dP={100*res[0][0]:+.3f}%  memory dP={100*res[0][1]:+.4f}% dfs8={100*res[0][2]:+.4f}%  (a_ini=3e-3: {100*res[1][1]:+.4f}%)')
json.dump(rows, open('results_memory_smooth_late.json', 'w'), indent=1)
