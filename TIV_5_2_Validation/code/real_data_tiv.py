"""ACTUAL-DATA confrontation of the TIV 5.2 eq.(8) effective model (Route B, GATE B label).

Data (public, real):
  * Planck 2018 CMB lensing (native, conservative multipoles 8-400)        [Planck 2018 VIII]
  * Planck 2018 high-l TTTEEE plik-lite (native)                           [Planck 2018 V]
  * SDSS/eBOSS DR16 BAO+RSD: LRG (z=0.38, 0.51, 0.698) and QSO (z=1.48)
    D_M/r_d, D_H/r_d, f sigma8 with full covariances                       [Alam et al. 2021]
Theory: MGCAMB patched with TIV eq.(8) (mugamma_par=4), validated (see validate_mgcamb_tiv.py).

Modes:
  fixed   : LCDM parameters fixed at Planck 2018 values; chi2 vs TIV parameters (conditional).
  profile : for each TIV point, minimize chi2 over (logA, omch2, A_planck) -- profile likelihood.
"""
import json, os, sys, time
import numpy as np
from cobaya.model import get_model

PK = os.path.expanduser('~/tiv/packages')
h = 0.6736

def info_for(beta2, eta, L_hMpc, n, sample_lcdm=False):
    mg = dict(MG_flag=1, pure_MG_flag=1, mugamma_par=4, GRtrans=0.001,
              B1=beta2, B2=eta, lambda1_2=(L_hMpc/h)**2, ss=n)
    if beta2 == 0 and eta == 0:
        mg = dict(MG_flag=0)
    params = {
        'ombh2': 0.02237, 'H0': 67.36, 'tau': 0.0544, 'ns': 0.9649, 'mnu': 0.06,
        'logA': {'prior': {'min': 2.9, 'max': 3.2}, 'ref': 3.044, 'drop': True} if sample_lcdm else 3.044,
        'As': {'value': 'lambda logA: 1e-10*np.exp(logA)'},
        'omch2': {'prior': {'min': 0.10, 'max': 0.14}, 'ref': 0.1200} if sample_lcdm else 0.1200,
        'A_planck': {'prior': {'dist': 'norm', 'loc': 1.0, 'scale': 0.0025}, 'ref': 1.0} if sample_lcdm else 1.0,
    }
    if not sample_lcdm:
        params['logA'] = {'value': 3.044, 'drop': True}
        params['As'] = {'value': 'lambda logA: 1e-10*np.exp(logA)'}
    return {
        'packages_path': PK,
        'likelihood': {'planck_2018_lensing.native': None,
                       'planck_2018_highl_plik.TTTEEE_lite_native': None,
                       'bao.sdss_dr16_baoplus_lrg': None,
                       'bao.sdss_dr16_baoplus_qso': None},
        'theory': {'camb': {'extra_args': dict(lens_potential_accuracy=1, **mg)}},
        'params': params,
        'debug': False,
    }

def chi2_breakdown(model, point):
    lp = model.loglikes(point, as_dict=True)[0]
    return {k: float(-2*v) for k, v in lp.items()}

def run_fixed(grid):
    rows = []
    for (b2, eta, L, n) in grid:
        t0 = time.time()
        m = get_model(info_for(b2, eta, L, n))
        c = chi2_breakdown(m, {})
        c['total'] = sum(c.values())
        rows.append(dict(beta2=b2, eta=eta, L=L, n=n, chi2=c))
        print(f'[fixed] beta2={b2:.4f} eta={eta:.4f} L={L} n={n}: ' +
              ', '.join(f'{k.split(".")[-1][:14]}={v:.2f}' for k, v in c.items()) +
              f'  ({time.time()-t0:.1f}s)', flush=True)
    return rows

def run_profile(grid):
    from scipy.optimize import minimize
    rows = []
    for (b2, eta, L, n) in grid:
        m = get_model(info_for(b2, eta, L, n, sample_lcdm=True))
        names = list(m.parameterization.sampled_params())
        def f(x):
            p = dict(zip(names, x))
            lp = m.loglikes(p, as_dict=False)[0]
            lpri = m.prior.logp(np.asarray(x, dtype=float))
            v = -2*(float(np.sum(lp)) + (lpri if np.isfinite(lpri) else -1e30))
            return v if np.isfinite(v) else 1e30
        x0 = [3.044, 0.1200, 1.0]
        res = minimize(f, x0, method='Nelder-Mead',
                       options=dict(xatol=1e-4, fatol=1e-3, maxiter=110,
                                    initial_simplex=[x0, [3.064, 0.12, 1.0], [3.044, 0.1215, 1.0], [3.044, 0.12, 1.003]]))
        p = dict(zip(names, res.x))
        c = chi2_breakdown(m, p)
        c['total_like'] = sum(c.values())
        rows.append(dict(beta2=b2, eta=eta, L=L, n=n, best=dict(zip(names, map(float, res.x))),
                         chi2=c, chi2_with_prior=float(res.fun), nfev=int(res.nfev)))
        print(f'[profile] beta2={b2:.4f} eta={eta:.4f} n={n}: chi2={res.fun:.3f} best={p} ' +
              ', '.join(f'{k.split(".")[-1][:14]}={v:.2f}' for k, v in c.items()), flush=True)
    return rows

if __name__ == '__main__':
    mode = sys.argv[1]
    outf = os.path.join(os.path.dirname(os.path.abspath(__file__)), f'results_real_data_{mode}.json')
    if mode == 'fixed':
        grid = [(0.0, 0.0, 2.0, 0.0)]
        for n in (0.0, 1.0):
            for bI in (0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3):
                grid.append((bI**2, 0.0, 2.0, n))
        for bI in (0.05, 0.1, 0.15):
            for er in (1.0, 2.0, 4.0):
                grid.append((bI**2, er*bI**2, 2.0, 0.0))
        rows = run_fixed(grid)
    else:
        full = [(0.0, 0.0, 2.0, 0.0)] + [(bI**2, 0.0, 2.0, 0.0) for bI in (0.05, 0.07, 0.1, 0.13)] \
             + [(0.01, 0.01, 2.0, 0.0), (0.0225, 0.0225, 2.0, 0.0)] \
             + [(bI**2, 0.0, 2.0, 1.0) for bI in (0.3, 0.5)]
        part, nparts = int(sys.argv[2]), int(sys.argv[3])
        grid = full[part::nparts]
        outf = outf.replace('.json', f'_part{part}.json')
        rows = run_profile(grid)
    json.dump(rows, open(outf, 'w'), indent=1)
    print('saved', outf)
