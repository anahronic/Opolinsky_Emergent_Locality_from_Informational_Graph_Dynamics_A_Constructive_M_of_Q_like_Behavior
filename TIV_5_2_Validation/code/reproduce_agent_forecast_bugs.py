"""Reproduce defects of the agent's Route-B code using ITS OWN functions (agent_zip copy)."""
import json, os, sys
import numpy as np
AG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agent_zip', '03_boltzmann_forecast', 'code')
sys.path.insert(0, os.path.abspath(AG))
from route_b_model import grow_mg, camb_background
bg = camb_background()
out = {}
z, om, E = bg['z'], bg['om_m'], bg['E']
iz0 = int(np.argmin(abs(z)))
# D-F2: pilot integrates only from z=0.3 (mask z <= zz+0.3) -> signal suppressed
k, beta, tau, xi = 0.5, 0.1, 0.5, 3.0
m = z <= 0.3 + 1e-9
trunc = (grow_mg(k, z[m], om[m], E[m], beta, tau, xi)[int(np.argmin(abs(z[m])))] /
         grow_mg(k, z[m], om[m], E[m], 0.0, tau, xi)[int(np.argmin(abs(z[m])))])**2
full = (grow_mg(k, z, om, E, beta, tau, xi)[iz0]/grow_mg(k, z, om, E, 0.0, tau, xi)[iz0])**2
print(f'D-F2 truncated-integration: P ratio (agent pilot, z<=0.3 only) = {trunc:.5f}; full z<=5 = {full:.5f}')
out['DF2'] = dict(trunc=float(trunc), full=float(full))
# D-F3: the 'LCDM' reference (beta=0) still contains the memory lag on the WHOLE Poisson source
lcdm_true = grow_mg(k, z, om, E, 0.0, 1e-4, xi)[iz0]
lcdm_lag = grow_mg(k, z, om, E, 0.0, 0.3, xi)[iz0]
print(f'D-F3 reference with lag tau=0.3 vs true LCDM growth at z=0: D_ratio = {lcdm_lag/lcdm_true:.4f} '
      f'(P ratio {(lcdm_lag/lcdm_true)**2:.4f}) -> the agent\'s "LCDM" baseline is not LCDM')
out['DF3'] = dict(D_ratio=float(lcdm_lag/lcdm_true))
# D-F1: kstar^2 = a^2/(xi^2 + cI^2 tau^2) adds h^-1Mpc^2 to (H0^-1)^2
tau_H0 = 0.3; c_over_H0_hMpc = 2997.92458
k_star_agent = 1/np.sqrt(xi**2 + tau_H0**2)
k_star_consistent = 1/np.sqrt(xi**2 + (tau_H0*c_over_H0_hMpc)**2)
print(f'D-F1 units: agent kstar(z=0) = {k_star_agent:.3f} h/Mpc; dimensionally consistent (c_I=1) = {k_star_consistent:.5f} h/Mpc')
out['DF1'] = dict(agent=float(k_star_agent), consistent=float(k_star_consistent))
# D-F4: beta enters linearly (mu = 1 + beta F) while the paper has beta_I^2: agent fiducial beta=0.2 <=> beta_I = 0.447
print(f'D-F4 mu normalisation: agent beta=0.2 corresponds to paper beta_I = {np.sqrt(0.2):.3f} (pilot 0.1)')
# D-F5: decision rule compares total chi2 to a reduced-chi2 threshold
dof = 34; crit = 1 + 3*np.sqrt(2/dof)
print(f'D-F5 decision rule: threshold {crit:.3f} (a reduced-chi2 number) compared with TOTAL chi2 18.5 -> category error; '
      f'18.5/34 = {18.5/34:.3f} < 1')
json.dump(out, open('results_agent_bug_repro.json', 'w'), indent=1)
