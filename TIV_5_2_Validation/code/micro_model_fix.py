"""TIV graph micro-model (eqs. (1)-(2) of TIV 5.2): structural audit + corrected stationary scan.

A. As written (agent's runs, noise = 0): link growth rate lambda_ij = eta*C_ij - gamma with
   |C_ij| < 1 and C_ij -> 0 when |sigma| << sqrt(delta). Without noise, sigma relaxes (-sigma term),
   C -> 0, K -> 0: absorbing 'vacuum'. For eta*C > gamma on aligned pairs, K grows without bound,
   violating the paper's own postulate K_ij in [0,1]. There is no bounded non-trivial attractor.
B. Corrected (declared minimal repair, consistent with the paper's postulates):
   Kdot = eta K (1-K) C - gamma K      (logistic saturation enforces K <= 1)
   sigmadot = sum_j K sigma_j/(sum_j K + eps) - sigma + sqrt(2D) xi_i(t)   (eq.(2) noise switched ON)
   Stationary measurements: xi_micro (state correlation vs hop distance on the support graph) and
   tau_micro (autocorrelation time of the coarse field), several seeds -> seed stability.
"""
import json, os, time
import numpy as np
from collections import deque

def rgg(N, L, r, rng):
    pos = rng.uniform(0, L, size=(N, 2))
    d = pos[:, None, :] - pos[None, :, :]
    d -= L*np.round(d/L)
    A = ((d**2).sum(-1) < r**2).astype(float)
    np.fill_diagonal(A, 0)
    return A

def hop_matrix(A, max_h=8):
    N = len(A); nb = [np.nonzero(A[i])[0] for i in range(N)]
    Dm = np.full((N, N), -1, dtype=int)
    for s in range(N):
        Dm[s, s] = 0; q = deque([s])
        while q:
            u = q.popleft()
            if Dm[s, u] >= max_h: continue
            for v in nb[u]:
                if Dm[s, v] < 0:
                    Dm[s, v] = Dm[s, u] + 1; q.append(v)
    return Dm

def simulate(eta, gamma, D, seed, N=300, L=10.0, r=1.3, eps=0.05, delta=0.1, dt=0.02,
             T_burn=150.0, T_meas=300.0, saturate=True, every=5):
    rng = np.random.default_rng(seed)
    A = rgg(N, L, r, rng)
    K = 0.5*A.copy()
    s = rng.normal(0, 1, N)
    nb, nm = int(T_burn/dt), int(T_meas/dt)
    snaps = []
    for step in range(nb + nm):
        C = np.outer(s, s)/(np.outer(np.abs(s), np.abs(s)) + delta)
        growth = eta*C*(1 - K) if saturate else eta*C
        K += dt*(growth - gamma)*K
        K = np.clip(K, 0.0, None)
        drive = (K @ s)/(K.sum(1) + eps) - s
        s = s + dt*drive + np.sqrt(2*D*dt)*rng.normal(0, 1, N)
        if step >= nb and (step - nb) % every == 0:
            snaps.append(s.copy())
        if not np.isfinite(K).all() or K.max() > 1e8:
            return dict(blowup=True, step=step, A=A)
    S = np.array(snaps)
    return dict(blowup=False, A=A, K=K, S=S, dt_s=dt*every)

def measure(sim, max_h=8):
    A, S = sim['A'], sim['S']
    Dm = hop_matrix(A, max_h)
    Sc = S - S.mean(0)
    Cm = (Sc.T @ Sc)/len(Sc)
    sd = np.sqrt(np.diag(Cm)); R = Cm/np.outer(sd, sd)
    hs, cs = [], []
    for hh in range(1, max_h + 1):
        m = Dm == hh
        if m.sum() > 50:
            hs.append(hh); cs.append(float(R[m].mean()))
    hs, cs = np.array(hs), np.array(cs)
    ok = cs > 0.02
    xi = float(-1/np.polyfit(hs[ok], np.log(cs[ok]), 1)[0]) if ok.sum() >= 3 else float('nan')
    # coarse field: projection on the smoothest non-trivial Laplacian mode of the support graph
    Lg = np.diag(A.sum(1)) - A
    w, V = np.linalg.eigh(Lg)
    phi = Sc @ V[:, 1]
    ac = np.correlate(phi, phi, 'full')[len(phi)-1:]; ac /= ac[0]
    ts = np.arange(len(ac))*sim['dt_s']
    m = (ac > 0.1) & (ts > 0)
    tau = float(-1/np.polyfit(ts[m], np.log(ac[m]), 1)[0]) if m.sum() >= 3 else float('nan')
    return dict(hops=hs.tolist(), corr=cs.tolist(), xi_hops=xi, tau_micro=tau,
                var_sigma=float(S.var()), Kbar_links=float(sim['K'][A > 0].mean()),
                frac_links_alive=float((sim['K'][A > 0] > 1e-3).mean()))

if __name__ == '__main__':
    out = {'A_as_written': [], 'B_corrected': []}
    # A: as written, no noise (agent's regime) -> collapse or blow-up
    for eta, gamma in ((0.3, 0.25), (0.6, 0.25), (1.2, 0.25)):
        sim = simulate(eta, gamma, D=0.0, seed=11, saturate=False, T_burn=80.0, T_meas=20.0)
        if sim['blowup']:
            row = dict(eta=eta, gamma=gamma, outcome='K blow-up (unbounded, violates K<=1)', t=sim['step']*0.02)
        else:
            row = dict(eta=eta, gamma=gamma, outcome='collapse' if sim['S'].var() < 1e-8 else 'nontrivial',
                       var_sigma=float(sim['S'].var()), Kmax=float(sim['K'].max()))
        out['A_as_written'].append(row); print('A', row)
    # B: corrected model, stationary scan with seeds
    for eta, gamma in ((0.6, 0.25), (1.2, 0.25), (1.2, 0.5)):
        for D in (0.05, 0.2):
            rows = []
            for seed in (11, 23, 37):
                t0 = time.time()
                sim = simulate(eta, gamma, D, seed)
                if sim['blowup']:
                    rows.append(dict(seed=seed, blowup=True)); continue
                mm = measure(sim); mm['seed'] = seed; rows.append(mm)
            xs = np.array([r['xi_hops'] for r in rows if 'xi_hops' in r])
            ts = np.array([r['tau_micro'] for r in rows if 'tau_micro' in r])
            summ = dict(eta=eta, gamma=gamma, D=D, runs=rows,
                        xi_mean=float(np.nanmean(xs)), xi_cv=float(np.nanstd(xs)/np.nanmean(xs)),
                        tau_mean=float(np.nanmean(ts)), tau_cv=float(np.nanstd(ts)/np.nanmean(ts)))
            out['B_corrected'].append(summ)
            print(f"B eta={eta} gamma={gamma} D={D}: xi = {summ['xi_mean']:.3f} hops (seed CV {100*summ['xi_cv']:.1f}%), "
                  f"tau = {summ['tau_mean']:.3f} (seed CV {100*summ['tau_cv']:.1f}%), "
                  f"var_sigma = {np.mean([r['var_sigma'] for r in rows]):.3f}, links alive = {np.mean([r['frac_links_alive'] for r in rows]):.2f}", flush=True)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_micro_model_fix.json'), 'w'), indent=1)
