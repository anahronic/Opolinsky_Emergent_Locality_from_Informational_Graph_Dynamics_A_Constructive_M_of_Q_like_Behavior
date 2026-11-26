"""Magnitude of TIV eq.(8) signatures at the paper's pilot values, computed with the
validated MGCAMB-TIV patch (full Boltzmann: CMB TT incl. late ISW, lensing, P(k), f sigma8).
Compares to the 'Indicative impact' column of TIV 5.2 Table (Sec. 3.5):
  Delta(f sigma8) ~ 3-7 %,  lensing shift ~ 2-4 %,  ISW phase lag ~ 2-5 % at l ~ 10-50.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import camb
from tiv_mg import make_pars, L_I_hMpc

zs = [0.0, 0.5, 1.0]
def run(model, **kw):
    r = camb.get_results(make_pars(camb, model=model, redshifts=zs, kmax=3.0, lmax=2000, **kw))
    kh, z, P = r.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=300)
    fs8 = r.get_fsigma8()[::-1]   # ordered z = 0, 0.5, 1
    cls = r.get_cmb_power_spectra(CMB_unit='muK', raw_cl=True)
    pp = r.get_lens_potential_cls(2000)[:, 0]
    tt = cls['total'][:, 0]
    return dict(kh=kh, P=P[::-1], fs8=fs8, pp=pp, tt=tt, s8=r.get_sigma8_0())

base = run('lcdm')
rows = []
h = 0.6736
# knee consistency: which c_I keeps kstar in the paper's window?
knee = []
for tau in (0.1, 0.3, 1.0):
    for cI in (1.0, 0.1, 0.01):
        L = L_I_hMpc(2.0, tau, cI, h)
        knee.append(dict(tau_Gyr=tau, c_I=cI, L_hMpc=float(L), kstar0_hMpc=float(1/L)))
print('kstar(z=0) for xi=2 h^-1 Mpc:')
for d in knee:
    print(f"  tau={d['tau_Gyr']:.1f} Gyr, c_I={d['c_I']:5.2f}: L={d['L_hMpc']:8.2f} h^-1 Mpc -> kstar={d['kstar0_hMpc']:.4f} h/Mpc")

for betaI in (0.1, 0.2, 0.3, 0.5):
    for n in (0.0, 1.0):
        for eta_rule in ('0', '2b2'):
            b2 = betaI**2
            eta = 0.0 if eta_rule == '0' else 2*b2
            m = run('tiv', beta2=b2, eta=eta, L_hMpc=2.0, n=n)
            kh = m['kh']
            def dP(k, iz=0):
                i = int(np.argmin(abs(kh - k)))
                return float(m['P'][iz, i]/base['P'][iz, i] - 1)
            row = dict(beta_I=betaI, beta2=b2, eta=eta, n=n, L_hMpc=2.0,
                       dfs8_z0=float(m['fs8'][0]/base['fs8'][0]-1),
                       dfs8_z05=float(m['fs8'][1]/base['fs8'][1]-1),
                       dfs8_z1=float(m['fs8'][2]/base['fs8'][2]-1),
                       ds8=float(m['s8']/base['s8']-1),
                       dP_k01=dP(0.1), dP_k03=dP(0.3), dP_k1=dP(1.0),
                       dCpp_L100=float(m['pp'][100]/base['pp'][100]-1),
                       dCpp_L400=float(m['pp'][400]/base['pp'][400]-1),
                       dTT_l2_30_max=float(np.max(np.abs(m['tt'][2:31]/base['tt'][2:31]-1))),
                       dTT_l10_50_max=float(np.max(np.abs(m['tt'][10:51]/base['tt'][10:51]-1))))
            rows.append(row)
            print(f"beta_I={betaI:.1f} n={n:.0f} eta={eta:.3f}: dfs8(z=0,.5,1)="
                  f"{100*row['dfs8_z0']:+.2f}%,{100*row['dfs8_z05']:+.2f}%,{100*row['dfs8_z1']:+.2f}%  "
                  f"dP(k=.1,.3,1)={100*row['dP_k01']:+.2f}%,{100*row['dP_k03']:+.2f}%,{100*row['dP_k1']:+.2f}%  "
                  f"dCpp(100,400)={100*row['dCpp_L100']:+.2f}%,{100*row['dCpp_L400']:+.2f}%  "
                  f"max|dTT| l=10-50: {100*row['dTT_l10_50_max']:.3f}%")
json.dump(dict(knee=knee, rows=rows, sigma8_lcdm=base['s8'], fs8_lcdm=base['fs8'].tolist()),
          open(os.path.join(os.path.dirname(__file__), 'results_pilot_signal.json'), 'w'), indent=1)
