import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from memory_qsa import solve, growth_obs
rows = []
for aon in (0.02, 0.05, 0.1, 0.2):
    for tau in (0.3, 1.0):
        for k in (0.05, 0.1, 0.3):
            s0 = solve(k, 0.0, 2.0, -aon, tau, 2.0, 'static'); ss = solve(k, 0.01, 2.0, -aon, tau, 2.0, 'static')
            st = solve(k, 0.01, 2.0, -aon, tau, 2.0, 'telegraph')
            d0, f0 = growth_obs(s0, 0.5); dS, fS = growth_obs(ss, 0.5); dT, fT = growth_obs(st, 0.5)
            r = dict(a_on=aon, tau=tau, k=k, dP_MG=(dS/d0)**2-1, dP_mem=(dT/dS)**2-1, dfs8_mem=dT*fT/(dS*fS)-1,
                     frac_of_MG=((dT/dS)**2-1)/((dS/d0)**2-1))
            rows.append(r)
            print(f"a_on={aon} tau={tau} k={k}: MG dP={100*r['dP_MG']:+.3f}%  memory dP={100*r['dP_mem']:+.3f}% ({100*r['frac_of_MG']:+.0f}% of MG)  dfs8_mem={100*r['dfs8_mem']:+.3f}%")
json.dump(rows, open('results_memory_aon_dependence.json', 'w'), indent=1)
