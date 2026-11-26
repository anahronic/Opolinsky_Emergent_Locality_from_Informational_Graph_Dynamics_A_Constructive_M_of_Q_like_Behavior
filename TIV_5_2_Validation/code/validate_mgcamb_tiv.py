"""Validation of the MGCAMB-TIV patch.
V1: beta2 = eta = 0 (MG_flag=1, mugamma_par=4) reproduces MG_flag=0 (LCDM) exactly.
V2: sub-horizon growth D(k,z) from MGCAMB vs an independent QSA growth ODE with the same mu(k,a).
V3: lensing: C_l^phiphi ratio vs Sigma = mu (1+gamma)/2 expectation (sign/size check).
"""
import json, sys, os
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(__file__))
import camb
from tiv_mg import make_pars, mu_gamma_tiv, PLANCK18

out = {}
zs = [0.0, 0.5, 1.0, 2.0]

def run(model, **kw):
    p = make_pars(camb, model=model, redshifts=zs, kmax=3.0, lmax=2000, **kw)
    r = camb.get_results(p)
    return p, r

# ---- V1
_, r0 = run('lcdm')
_, r1 = run('tiv', beta2=0.0, eta=0.0)
kh, z, P0 = r0.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=200)
_, _, P1 = r1.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=200)
cl0 = r0.get_lens_potential_cls(2000)[:, 0]
cl1 = r1.get_lens_potential_cls(2000)[:, 0]
v1_pk = float(np.max(np.abs(P1 / P0 - 1)))
v1_cl = float(np.max(np.abs(cl1[2:] / cl0[2:] - 1)))
tt0 = r0.get_cmb_power_spectra(CMB_unit='muK')['total'][2:2000, 0]
tt1 = r1.get_cmb_power_spectra(CMB_unit='muK')['total'][2:2000, 0]
v1_tt = float(np.max(np.abs(tt1 / tt0 - 1)))
print(f'V1 GR limit: max|dP/P|={v1_pk:.2e}, max|dCl_phiphi|={v1_cl:.2e}, max|dTT|={v1_tt:.2e}')
out['V1'] = dict(max_dP=v1_pk, max_dClpp=v1_cl, max_dTT=v1_tt)

# ---- V2: MGCAMB growth vs independent QSA ODE
beta2, eta, L, n = 0.04, 0.0, 3.0, 1.0
_, rT = run('tiv', beta2=beta2, eta=eta, L_hMpc=L, n=n)
_, _, PT = rT.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=200)
ratio_camb = PT / P0   # shape (nz, nk)

Om0 = (PLANCK18['ombh2'] + PLANCK18['omch2'] + 0.06 / 93.14) / (PLANCK18['H0'] / 100)**2

def qsa_growth(k, mu_on=True, a_ini=1e-2):
    def rhs(lna, y):
        a = np.exp(lna)
        E2 = Om0 * a**-3 + (1 - Om0)
        Om = Om0 * a**-3 / E2
        dlnE = -1.5 * Om
        mu = mu_gamma_tiv(k, a, beta2, eta, L, n, Om0)[0] if mu_on else 1.0
        d, dp = y
        return [dp, -(2 + dlnE) * dp + 1.5 * Om * mu * d]
    sol = solve_ivp(rhs, [np.log(a_ini), 0.0], [a_ini, a_ini], dense_output=True,
                    rtol=1e-10, atol=1e-13)
    return sol

rows = []
for kk in (0.05, 0.1, 0.2, 0.5, 1.0):
    s1, s0 = qsa_growth(kk, True), qsa_growth(kk, False)
    for iz, zz in enumerate(zs):
        lna = -np.log(1 + zz)
        q = (s1.sol(lna)[0] / s0.sol(lna)[0])**2
        ik = int(np.argmin(np.abs(kh - kk)))
        c = ratio_camb[iz, ik]
        rows.append(dict(k=kk, z=zz, ratio_qsa=float(q), ratio_mgcamb=float(c),
                         rel_diff_of_excess=float((c - q) / max(q - 1, 1e-12))))
        print(f'V2 k={kk:4.2f} z={zz:3.1f}: P_TIV/P_LCDM MGCAMB={c:.5f}  QSA={q:.5f}')
out['V2'] = rows

# ---- V3: lensing potential ratio with slip
_, rS = run('tiv', beta2=0.04, eta=0.08, L_hMpc=3.0, n=1.0)
clS = rS.get_lens_potential_cls(2000)[:, 0]
clT = rT.get_lens_potential_cls(2000)[:, 0]
for ell in (30, 100, 300, 1000):
    print(f'V3 l={ell}: Clpp(beta2=.04,eta=0)/LCDM={clT[ell]/cl0[ell]:.4f}; '
          f'(beta2=.04,eta=.08)/LCDM={clS[ell]/cl0[ell]:.4f}  [Sigma-1 ~ beta2 - eta/2 = 0 expected -> ~1]')
out['V3'] = {str(l): dict(eta0=float(clT[l]/cl0[l]), eta008=float(clS[l]/cl0[l])) for l in (30, 100, 300, 1000)}
json.dump(out, open(os.path.join(os.path.dirname(__file__), 'results_validate_mgcamb_tiv.json'), 'w'), indent=1)
