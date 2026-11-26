"""Validate the smooth late-onset TIV amplitude (ss<0) in MGCAMB2 against the independent QSA solver."""
import json, os, sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import camb
from tiv_mg import make_pars
Om0 = (0.02237 + 0.12 + 0.06/93.14)/0.6736**2
def qsa(k, b2, aon, a_ini=1e-3):
    def rhs(l, y):
        a = np.exp(l); E2 = Om0*a**-3 + 1 - Om0; Om = Om0*a**-3/E2
        A = 1/(1 + (aon/a)**4)
        mu = 1 + b2*A*k**2/(k**2 + (a/2.0)**2)
        return [y[1], -(2 - 1.5*Om)*y[1] + 1.5*Om*mu*y[0]]
    s = solve_ivp(rhs, [np.log(a_ini), 0], [a_ini, a_ini], rtol=1e-10, atol=1e-14)
    return s.y[0, -1]
def run(model, **kw):
    p = make_pars(camb, model=model, redshifts=[0.0], kmax=3.0, lmax=1500, **kw)
    r = camb.get_results(p)
    kh, z, P = r.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=300)
    return kh, P[0], r.get_sigma8_0(), r.get_lens_potential_cls(1500)[:, 0]
out = {}
kh, P0, s0, c0 = run('lcdm')
for aon in (0.02, 0.1, 0.25):
    _, P1, s1, c1 = run('tiv', beta2=0.01, eta=0.0, L_hMpc=2.0, n=-aon)
    rows = []
    for k in (0.05, 0.1, 0.3, 0.5, 1.0):
        i = int(np.argmin(abs(kh - k))); q = (qsa(k, 0.01, aon)/qsa(k, 0.0, aon))**2
        rows.append(dict(k=k, mgcamb=float(P1[i]/P0[i]), qsa=float(q)))
        print(f'a_on={aon}: k={k}: MGCAMB2 P ratio {P1[i]/P0[i]:.5f}  QSA {q:.5f}')
    _, P2, s2, c2 = run('tiv', beta2=0.0, eta=0.02, L_hMpc=2.0, n=-aon)
    print(f'a_on={aon}: pure slip eta=0.02: dsigma8={100*(s2/s0-1):+.4f}%  dCpp(100,400,1000)=' +
          ', '.join(f'{100*(c2[L]/c0[L]-1):+.3f}%' for L in (100, 400, 1000)))
    out[str(aon)] = dict(rows=rows, slip_dsigma8=float(s2/s0-1), slip_dCpp=[float(c2[L]/c0[L]-1) for L in (100, 400, 1000)])
json.dump(out, open('results_validate_smooth_onset.json', 'w'), indent=1)
