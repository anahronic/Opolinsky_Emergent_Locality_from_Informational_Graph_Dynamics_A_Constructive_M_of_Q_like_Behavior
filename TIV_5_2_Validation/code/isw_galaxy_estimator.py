"""ISW x galaxy cross-correlation: estimator and Gaussian covariance (closes the 'ISW-phase without
estimator' item). Standard estimator: hat C_l^{Tg} = sum_m a^T_lm a^g*_lm /(2l+1), with
  Var(C_l^{Tg}) = [ (C_l^{Tg})^2 + C_l^{TT} (C_l^{gg} + 1/n_bar) ] / ((2l+1) f_sky).
S/N of the TIV-LCDM difference:  (S/N)^2 = sum_l (Delta C_l^{Tg})^2 / Var(C_l^{Tg}).
Galaxy samples: Gaussian windows (z=0.3,0.6,1.0; sigma_z=0.1,0.15,0.2; b=1.2,1.5,2.0), n_bar = 10 / arcmin^2 total,
f_sky = 0.4 (Stage-IV-like, optimistic). Theory: MGCAMB2-TIV (late onset a_on=0.02 and n=1).
Bins treated as independent (conservative-to-neutral for a difference test).
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import camb
from camb.sources import GaussianSourceWindow
from tiv_mg import make_pars

LMAX = 300
WIN = [(0.3, 0.1, 1.2), (0.6, 0.15, 1.5), (1.0, 0.2, 2.0)]
nbar_sr = 10*(180*60/np.pi)**2/3      # per bin, galaxies per steradian

def cls(model, **kw):
    p = make_pars(camb, model=model, redshifts=[0.0], kmax=2.0, lmax=LMAX, lens=False, **kw)
    p.Want_CMB = True
    p.SourceWindows = [GaussianSourceWindow(redshift=z, source_type='counts', bias=b, sigma=s) for z, s, b in WIN]
    p.SourceTerms.limber_windows = True
    p.SourceTerms.counts_lensing = False
    r = camb.get_results(p)
    d = r.get_cmb_unlensed_scalar_array_dict(raw_cl=True)
    return d

base = cls("lcdm"); import sys as _s
ell = np.arange(2, LMAX + 1)
out = {}
cases = [('late_b0.1', dict(beta2=0.01, eta=0.0, L_hMpc=2.0, n=-0.02)),
         ('late_b0.1_eta=b2', dict(beta2=0.01, eta=0.01, L_hMpc=2.0, n=-0.02)),
         ('late_b0.2', dict(beta2=0.04, eta=0.0, L_hMpc=2.0, n=-0.02)),
         ('n1_b0.3', dict(beta2=0.09, eta=0.0, L_hMpc=2.0, n=1.0)),
         ('n1_b0.5', dict(beta2=0.25, eta=0.0, L_hMpc=2.0, n=1.0))]
# total ISW-galaxy S/N in LCDM (sanity: expected ~ few sigma per bin)
sn_lcdm = 0.0
for i in range(1, len(WIN) + 1):
    ctg, ctt, cgg = base[f'TxW{i}'][ell], base['TxT'][ell], base[f'W{i}xW{i}'][ell]
    var = (ctg**2 + ctt*(cgg + 1/nbar_sr))/((2*ell + 1)*0.4)
    sn_lcdm += np.sum(ctg**2/var)
print(f'LCDM ISW-galaxy total S/N (3 bins, f_sky=0.4) = {np.sqrt(sn_lcdm):.2f}')
out['lcdm_SN'] = float(np.sqrt(sn_lcdm))
for name, kw in cases:
    m = cls('tiv', **kw)
    sn2 = 0.0; rel = []
    for i in range(1, len(WIN) + 1):
        ctg, ctt, cgg = base[f'TxW{i}'][ell], base['TxT'][ell], base[f'W{i}xW{i}'][ell]
        var = (ctg**2 + ctt*(cgg + 1/nbar_sr))/((2*ell + 1)*0.4)
        d = m[f'TxW{i}'][ell] - ctg
        sn2 += np.sum(d**2/var)
        rel.append(float(np.median(d[8:100]/ctg[8:100])))
    out[name] = dict(SN_difference=float(np.sqrt(sn2)), median_rel_change_l10_100=rel)
    print(f'{name}: S/N(TIV-LCDM) = {np.sqrt(sn2):.3f}; median Delta C^Tg/C^Tg (l=10-100) per bin = {[round(100*x,2) for x in rel]}%')
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_isw_galaxy.json'), 'w'), indent=1)
