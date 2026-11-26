"""hi_class (built from miguelzuma/hi_class_public) usage:
H1: LCDM cross-validation hi_class vs MGCAMB(MG_flag=0): P(k), C_l^TT, C_l^phiphi.
H2: healthy Horndeski in the alpha basis (propto_omega: alpha_i = x_i Omega_DE) -> P(k) ratio shape:
    QSA mu is scale-independent on sub-horizon scales (no mass scale) -> cannot produce the TIV knee;
    i.e. the TIV knee singles out the Yukawa (massive) branch of scalar-tensor theory, not alpha-basis Horndeski.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hiclassy import HiClass as Class
import camb
from tiv_mg import make_pars, PLANCK18

h = PLANCK18['H0']/100
common = {'h': h, 'omega_b': PLANCK18['ombh2'], 'omega_cdm': PLANCK18['omch2'], 'A_s': PLANCK18['As'],
          'n_s': PLANCK18['ns'], 'tau_reio': PLANCK18['tau'], 'N_ur': 2.0328, 'N_ncdm': 1, 'm_ncdm': 0.06,
          'output': 'tCl,pCl,lCl,mPk', 'lensing': 'yes', 'l_max_scalars': 2000, 'P_k_max_h/Mpc': 3.0, 'z_max_pk': 1.0}
out = {}
cl = Class(); cl.set(common); cl.compute()
ks = np.array([0.01, 0.05, 0.1, 0.3, 0.5, 1.0])
P_class = np.array([cl.pk(k*h, 0.0)*h**3 for k in ks])
cls_c = cl.lensed_cl(2000)
r = camb.get_results(make_pars(camb, 'lcdm', redshifts=[0.0], kmax=3.0, lmax=2000))
kh, z, Pc = r.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=400)
P_camb = np.interp(ks, kh, Pc[0])
Tcmb = 2.7255e6
tt_camb = r.get_cmb_power_spectra(CMB_unit='muK', raw_cl=True)['total'][:, 0]
pp_camb = r.get_lens_potential_cls(2000, raw_cl=True)[:, 0]
ells = np.array([10, 100, 500, 1000, 1500])
tt_ratio = (cls_c['tt'][ells]*Tcmb**2)/tt_camb[ells]
pp_ratio = cls_c['pp'][ells]/pp_camb[ells]
print('H1 P(k) hi_class/CAMB:', dict(zip(ks.tolist(), np.round(P_class/P_camb, 4).tolist())))
print('H1 TT  hi_class/CAMB:', dict(zip(ells.tolist(), np.round(tt_ratio, 4).tolist())))
print('H1 pp  hi_class/CAMB:', dict(zip(ells.tolist(), np.round(pp_ratio, 4).tolist())))
out['H1'] = dict(k=ks.tolist(), Pk_ratio=(P_class/P_camb).tolist(), ell=ells.tolist(),
                 TT_ratio=tt_ratio.tolist(), pp_ratio=pp_ratio.tolist())
cl.struct_cleanup(); cl.empty()

# H2: alpha-basis Horndeski
res = {}
for xb, xm in ((0.2, 0.0), (0.4, 0.2)):
    c2 = Class()
    p = dict(common); p.update({'Omega_Lambda': 0, 'Omega_fld': 0, 'Omega_smg': -1, 'gravity_model': 'propto_omega',
                                'parameters_smg': f'1.0, {xb}, {xm}, 0.0, 1.0', 'expansion_model': 'lcdm',
                                'expansion_smg': '0.5', 'output': 'mPk'})
    for kk in ('lensing', 'l_max_scalars'):
        p.pop(kk, None)
    c2.set(p); c2.compute()
    ratio = np.array([c2.pk(k*h, 0.0)*h**3 for k in ks])/P_class
    res[f'xb={xb},xm={xm}'] = ratio.tolist()
    print(f'H2 propto_omega x_b={xb}, x_m={xm}: P/P_LCDM at k={ks.tolist()} ->', np.round(ratio, 4).tolist())
    c2.struct_cleanup(); c2.empty()
out['H2'] = dict(k=ks.tolist(), ratios=res)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_hiclass_check.json'), 'w'), indent=1)
