"""Stage-IV-like distinguishability forecast: TIV eq.(8) vs fitted competitors (full Boltzmann).

Truth: TIV (MGCAMB-TIV patch). Competitors fitted to the noiseless truth vector, chi2_min
reported (Delta chi2 interpretation: < 4 degenerate, 4-9 marginal, > 9 distinguishable; nested
models -- no conversion to sigma beyond this rule-of-thumb).

Data vector (declared assumptions, FORECAST ONLY):
  * f sigma8(z), z = 0.15..1.95 (10 bins), 1.0 % error each, independent (DESI+Euclid-like, optimistic)
  * D_M(z)/r_d at the same z, 0.3 % each (pins the background; BAO-like)
  * C_L^{phi phi}, L = 30..1000, 18 log bins, f_sky = 0.4,
    sigma/C = sqrt(2/((2L+1) f_sky dL)) (1 + 0.2 (L/500)^2)  (CMB-S4-like reconstruction noise proxy)
  * Priors from primary CMB: ln(1e10 As) +- 0.014, omch2 +- 0.0012 (Planck 2018-like), Gaussian.
Competitors:
  LCDM          : free (lnAs, omch2)
  k-essence     : CAMB DarkEnergyFluid, free (lnAs, omch2, w0, log10 cs2), wa = 0
  Yukawa-ST     : Horndeski Brans-Dicke-like with mass: TIV slot with eta tied to 2 b2/(1+b2),
                  free (lnAs, omch2, b2, L), same amplitude time dependence n as truth
"""
import json, os, sys, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import camb
from tiv_mg import PLANCK18

ZB = np.linspace(0.15, 1.95, 10)
Ledges = np.unique(np.round(np.geomspace(30, 1000, 19)).astype(int))
h = PLANCK18['H0']/100

GT = float(os.environ.get('TIV_GRTRANS', '0.01'))

def predict(model, lnAs=3.044, omch2=0.12, b2=0.0, eta=0.0, L=2.0, n=0.0, w0=-1.0, lcs2=0.0):
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=PLANCK18['H0'], ombh2=PLANCK18['ombh2'], omch2=omch2, mnu=0.06, tau=0.0544)
    pars.InitPower.set_params(As=1e-10*np.exp(lnAs), ns=PLANCK18['ns'])
    pars.set_for_lmax(1100, lens_potential_accuracy=1)
    pars.set_matter_power(redshifts=list(ZB[::-1]) + [0.0], kmax=2.0)
    if model in ('tiv', 'st'):
        e = 2*b2/(1 + b2) if model == 'st' else eta
        pars.set_mgparams(MG_flag=1, pure_MG_flag=1, mugamma_par=4, GRtrans=GT,
                          B1=b2, B2=e, lambda1_2=(L/h)**2, ss=n)
    else:
        pars.set_mgparams(MG_flag=0)
    if model == 'kess':
        pars.set_dark_energy(w=w0, cs2=10**lcs2, wa=0, dark_energy_model='fluid')
    r = camb.get_results(pars)
    fs8 = np.array(r.get_fsigma8())[::-1][1:]            # ascending z, drop z=0
    der = r.get_derived_params()
    DM = r.comoving_radial_distance(ZB)/der['rdrag']
    pp = r.get_lens_potential_cls(1100)[:, 0]
    Lc = np.array([0.5*(Ledges[i] + Ledges[i+1]) for i in range(len(Ledges)-1)])
    ppb = np.array([pp[Ledges[i]:Ledges[i+1]].mean() for i in range(len(Ledges)-1)])
    return dict(fs8=fs8, DM=DM, pp=ppb, Lc=Lc)

def errors(truth):
    dL = np.diff(Ledges)
    Lc = truth['Lc']
    s_pp = truth['pp']*np.sqrt(2/((2*Lc + 1)*0.4*dL))*(1 + 0.2*(Lc/500)**2)
    return dict(fs8=0.01*truth['fs8'], DM=0.003*truth['DM'], pp=s_pp)

def chi2(pred, truth, err):
    return float(sum(np.sum(((pred[k] - truth[k])/err[k])**2) for k in ('fs8', 'DM', 'pp')))

def prior(lnAs, omch2):
    return ((lnAs - 3.044)/0.014)**2 + ((omch2 - 0.12)/0.0012)**2

def fit(model, truth, err, n):
    if model == 'lcdm':
        x0 = [3.044, 0.12]
        f = lambda x: chi2(predict('lcdm', x[0], x[1]), truth, err) + prior(x[0], x[1])
        steps = [[3.06, 0.12], [3.044, 0.1215]]
    elif model == 'kess':
        x0 = [3.044, 0.12, -0.98, -3.0]
        f = lambda x: (chi2(predict('kess', x[0], x[1], w0=min(x[2], -0.334), lcs2=np.clip(x[3], -6, 0)), truth, err)
                       + prior(x[0], x[1]))
        steps = [[3.06, 0.12, -0.98, -3.0], [3.044, 0.1215, -0.98, -3.0], [3.044, 0.12, -0.93, -3.0], [3.044, 0.12, -0.98, -1.5]]
    elif model == 'st':
        x0 = [3.044, 0.12, truth['_b2'] if truth['_b2'] > 0 else 0.002, 2.0]
        f = lambda x: (chi2(predict('st', x[0], x[1], b2=max(x[2], 0.0), L=max(x[3], 0.05), n=n), truth, err)
                       + prior(x[0], x[1]))
        steps = [[3.06, 0.12, x0[2], 2.0], [3.044, 0.1215, x0[2], 2.0], [3.044, 0.12, x0[2]*1.5 + 1e-3, 2.0], [3.044, 0.12, x0[2], 4.0]]
    simplex = [x0] + steps
    res = minimize(f, x0, method='Nelder-Mead', options=dict(initial_simplex=simplex, maxiter=90, xatol=1e-3, fatol=5e-3))
    return dict(chi2_min=float(res.fun), x=[float(v) for v in res.x], nfev=int(res.nfev))

if __name__ == '__main__':
    cases = [dict(name='late_b0.1_eta0', b2=0.01, eta=0.0, n=-0.02),
             dict(name='late_b0.1_eta=b2', b2=0.01, eta=0.01, n=-0.02),
             dict(name='late_b0.05_eta0', b2=0.0025, eta=0.0, n=-0.02),
             dict(name='n1_b0.3_eta0', b2=0.09, eta=0.0, n=1.0),
             dict(name='n1_b0.5_eta0', b2=0.25, eta=0.0, n=1.0)]
    sel = sys.argv[1:] or [c['name'] for c in cases]
    out = {}
    for c in cases:
        if c['name'] not in sel:
            continue
        t0 = time.time()
        truth = predict('tiv', b2=c['b2'], eta=c['eta'], L=2.0, n=c['n'])
        truth['_b2'] = c['b2']
        err = errors(truth)
        ref = predict('lcdm')
        sn = chi2(ref, truth, err)
        row = dict(case=c, chi2_vs_fiducial_LCDM=sn)
        for m in ('lcdm', 'kess', 'st'):
            row[m] = fit(m, truth, err, c['n'])
        out[c['name']] = row
        print(f"{c['name']}: chi2(fiducial LCDM)={sn:.2f} | LCDM fit {row['lcdm']['chi2_min']:.2f} | "
              f"k-essence fit {row['kess']['chi2_min']:.2f} (w0={row['kess']['x'][2]:.3f}, log cs2={row['kess']['x'][3]:.2f}) | "
              f"Yukawa-ST fit {row['st']['chi2_min']:.2f} (b2={row['st']['x'][2]:.4f}, L={row['st']['x'][3]:.2f})  [{time.time()-t0:.0f}s]", flush=True)
        tag = '_'.join(sel) if len(sel) < len(cases) else 'all'
        json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'results_forecast_{tag}.json'), 'w'), indent=1)
