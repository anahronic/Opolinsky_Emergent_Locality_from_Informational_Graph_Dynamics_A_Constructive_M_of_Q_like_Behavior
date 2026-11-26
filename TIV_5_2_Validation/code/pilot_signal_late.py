"""Signal sizes for the late-onset constant-amplitude TIV model (MG on for z < 99, GRtrans=0.01)."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import camb
from tiv_mg import make_pars
zs = [0.0, 0.5, 1.0]
def run(model, gt=0.01, **kw):
    p = make_pars(camb, model=model, redshifts=zs, kmax=3.0, lmax=2000, **kw)
    if model == 'tiv':
        p.GRtrans = gt
    r = camb.get_results(p)
    kh, z, P = r.get_matter_power_spectrum(minkh=1e-3, maxkh=2.0, npoints=300)
    return dict(kh=kh, P=P[::-1], fs8=np.array(r.get_fsigma8()[::-1]), pp=r.get_lens_potential_cls(2000)[:, 0],
                tt=r.get_cmb_power_spectra(CMB_unit='muK', raw_cl=True)['total'][:, 0], s8=r.get_sigma8_0())
b = run('lcdm'); rows = []
for bI in (0.05, 0.1, 0.15, 0.2):
    for er in (0.0, 1.0):
        m = run('tiv', beta2=bI**2, eta=er*bI**2, L_hMpc=2.0, n=0.0)
        i = lambda k: int(np.argmin(abs(m['kh'] - k)))
        row = dict(beta_I=bI, eta=er*bI**2, dfs8=[float(x) for x in m['fs8']/b['fs8'] - 1], ds8=float(m['s8']/b['s8'] - 1),
                   dP=[float(m['P'][0, i(k)]/b['P'][0, i(k)] - 1) for k in (0.1, 0.3, 1.0)],
                   dCpp=[float(m['pp'][L]/b['pp'][L] - 1) for L in (100, 400)],
                   dTT_lowl_max=float(np.max(np.abs(m['tt'][2:51]/b['tt'][2:51] - 1))))
        rows.append(row)
        print(f"beta_I={bI} eta={row['eta']:.4f}: dfs8(z=0,.5,1)={[round(100*x,2) for x in row['dfs8']]}% ds8={100*row['ds8']:.2f}% "
              f"dP(.1,.3,1)={[round(100*x,2) for x in row['dP']]}% dCpp(100,400)={[round(100*x,2) for x in row['dCpp']]}% max|dTT|(l<=50)={100*row['dTT_lowl_max']:.2f}%")
json.dump(rows, open('results_pilot_signal_late.json', 'w'), indent=1)
