import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import camb
from tiv_mg import make_pars
def run(model, gt=0.01, **kw):
    p = make_pars(camb, model=model, redshifts=[0.0], kmax=2.0, lmax=1500, **kw)
    if model == 'tiv': p.GRtrans = gt
    r = camb.get_results(p)
    return np.array(r.get_fsigma8()), r.get_lens_potential_cls(1500)[:, 0], r.get_sigma8_0()
f0, c0, s0 = run('lcdm')
for n in (0.0, 1.0):
    for gt in (0.01, 0.1, 0.5):
        f, c, s = run('tiv', gt=gt, beta2=0.0, eta=0.02, L_hMpc=2.0, n=n)
        print(f'n={n:.0f} GRtrans={gt}: beta2=0, eta=0.02 -> dsigma8={100*(s/s0-1):+.3f}%  dCpp(L=100,400,1000)=' +
              ', '.join(f'{100*(c[L]/c0[L]-1):+.3f}%' for L in (100, 400, 1000)))
