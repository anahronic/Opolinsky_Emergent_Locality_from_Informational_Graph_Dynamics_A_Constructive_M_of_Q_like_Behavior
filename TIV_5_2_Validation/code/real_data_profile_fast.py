"""Profile likelihood over (logA, omch2, A_planck) for TIV points -- Gauss-Newton step from LCDM Hessian.

chi2(beta, th0 + d) ~ chi2_0 + G.d + 1/2 d.H.d  ->  d* = -H^-1 G,  chi2_min ~ chi2_0 - 1/2 G.H^-1.G
H: Hessian of chi2 (incl. A_planck Gaussian prior) at the LCDM point (finite differences, once).
G: gradient at each TIV point (central differences). The quoted chi2_prof is the EXACT chi2
re-evaluated at th0 + d* (an upper bound on the true profile minimum) -- one Newton step, then a
second step if it still decreases.
Usage: python real_data_profile_fast.py <GRtrans> <tag>
"""
import json, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import real_data_tiv as R
from cobaya.model import get_model

GT = float(sys.argv[1]) if len(sys.argv) > 2 and __name__ == "__main__" else 0.001; TAG = sys.argv[2] if len(sys.argv) > 2 and __name__ == "__main__" else "x"
names = ['logA', 'omch2', 'A_planck']
th0 = np.array([3.044, 0.1200, 1.0])
hstep = np.array([0.01, 0.0008, 0.0025])

def make(b2, eta, n):
    info = R.info_for(b2, eta, 2.0, n, sample_lcdm=True)
    if b2 > 0 or eta > 0:
        info['theory']['camb']['extra_args']['GRtrans'] = GT
    return get_model(info)

def chi2(m, th):
    p = dict(zip(names, th))
    lp = m.loglikes(p, as_dict=True)[0]
    tot = -2*sum(lp.values()) + ((th[2] - 1.0)/0.0025)**2
    return tot, {k: -2*v for k, v in lp.items()}

def grad(m, th):
    g = np.zeros(3)
    for i in range(3):
        e = np.zeros(3); e[i] = hstep[i]
        g[i] = (chi2(m, th + e)[0] - chi2(m, th - e)[0])/(2*hstep[i])
    return g

def hessian(m, th):
    Hm = np.zeros((3, 3)); f0 = chi2(m, th)[0]
    for i in range(3):
        for j in range(i, 3):
            ei = np.zeros(3); ei[i] = hstep[i]; ej = np.zeros(3); ej[j] = hstep[j]
            if i == j:
                Hm[i, i] = (chi2(m, th + ei)[0] - 2*f0 + chi2(m, th - ei)[0])/hstep[i]**2
            else:
                Hm[i, j] = Hm[j, i] = (chi2(m, th + ei + ej)[0] - chi2(m, th + ei - ej)[0]
                                       - chi2(m, th - ei + ej)[0] + chi2(m, th - ei - ej)[0])/(4*hstep[i]*hstep[j])
    return Hm

if __name__ == '__main__':
    t0 = time.time()
    m0 = make(0.0, 0.0, 0.0)
    Hm = hessian(m0, th0)
    Hinv = np.linalg.inv(Hm)
    # LCDM own profile (start point for comparisons)
    g0 = grad(m0, th0); d0 = -Hinv @ g0
    c_l, br_l = chi2(m0, th0 + d0)
    print(f'LCDM: chi2(th0)={chi2(m0, th0)[0]:.3f}, profiled={c_l:.3f}, shift={d0}  [{time.time()-t0:.0f}s]', flush=True)
    rows = [dict(beta2=0.0, eta=0.0, n=0.0, chi2_prof=c_l, th=(th0 + d0).tolist(), breakdown=br_l)]
    N0 = float(os.environ.get('TIV_N0', '0'))   # n<0: smooth late onset at a_on = -n
    import camb as _c; print('camb module:', _c.__file__, ' N0 =', N0, flush=True)
    if os.environ.get('TIV_GRID') == 'n1':
        grid = [(b**2, 0.0, 1.0) for b in (0.3, 0.5, 0.7)]
    else:
        grid = [(b**2, 0.0, N0) for b in (0.05, 0.1, 0.15, 0.2)] + [(b**2, b**2, N0) for b in (0.1, 0.15)] \
             + [(b**2, 2*b**2, N0) for b in (0.1,)]
    for (b2, eta, n) in grid:
        m = make(b2, eta, n)
        g = grad(m, th0); d = -Hinv @ g
        c1, br = chi2(m, th0 + d)
        # second Newton step from the new point (gradient re-evaluated, same Hessian)
        g2 = grad(m, th0 + d); d2 = d - Hinv @ g2
        c2, br2 = chi2(m, th0 + d2)
        if c2 < c1:
            c1, br, d = c2, br2, d2
        rows.append(dict(beta2=b2, eta=eta, n=n, chi2_fixed=chi2(m, th0)[0], chi2_prof=c1, th=(th0 + d).tolist(), breakdown=br))
        print(f'beta_I={np.sqrt(b2):.3f} eta={eta:.4f} n={n:.0f}: chi2_fixed={rows[-1]["chi2_fixed"]:.2f} chi2_prof={c1:.2f} '
              f'(dchi2_prof vs LCDM = {c1 - c_l:+.2f}); best logA={th0[0]+d[0]:.4f} omch2={th0[1]+d[1]:.5f} A_pl={th0[2]+d[2]:.4f}  [{time.time()-t0:.0f}s]', flush=True)
    json.dump(dict(GRtrans=GT, hessian=Hm.tolist(), rows=rows),
              open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f'results_profile_fast_{TAG}.json'), 'w'), indent=1)
