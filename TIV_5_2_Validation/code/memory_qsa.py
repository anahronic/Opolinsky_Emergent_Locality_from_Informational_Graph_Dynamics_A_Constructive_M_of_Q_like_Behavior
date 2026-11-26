"""Memory (tau_I) signature of TIV 5.2 in linear cosmology -- independent QSA pipeline.

Model (declared Route-B realization of the paper's causal kernel, Sec. 3.4):
  kernel K(x,y) = Theta(y) e^{-y} sin(sqrt(x^2-b^2) y)/sqrt(x^2-b^2),  x = k_phys xi_I, y = dt/tau_I
  <=> Green function of   tau^2 X'' + 2 tau X' + Omega^2 X = Omega^2 X_static,
      Omega^2 = 1 + (k xi/a)^2 - beta_I^2   (unit static response; t = cosmic time).
  The memory acts on the MG excess only: X_static = (mu_s - 1) delta,  mu_eff = 1 + X/delta,
  so beta_I -> 0 recovers GR exactly (fixes defect D-F3 of the agent's code, where the
  'LCDM' reference itself lagged).
  A second, cruder realization (first-order lag, rate 1/tau, k-independent; the agent's choice)
  is evaluated too, as an UPPER bound on the memory effect.

Result quantities: fractional change of the MG-induced signal caused by memory, i.e.
  R = [obs(memory) - obs(static)] / [obs(static) - obs(LCDM)],   and absolute changes.
Also demonstrates the equivalence theorem: in linear theory mu_eff(k,a) = 1 + X/delta is
independent of the initial amplitude, so ANY linear causal memory is reproduced exactly by an
instantaneous, time-dependent mu_eff(k,a) for growing-mode observables.
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp

Om0, h = 0.3138, 0.6736
H0_per_Gyr = 0.06736 * 1.0227      # H0 in 1/Gyr (h*100 km/s/Mpc -> 1/Gyr): 1 km/s/Mpc = 1.0227e-3 /Gyr
OL0 = 1 - Om0

def E(a):
    return np.sqrt(Om0*a**-3 + OL0)

def mu_static(k, a, b2, L, n):
    A = 1.0/(1.0 + (-n/a)**4) if n < 0 else ((OL0/E(a)**2)/OL0)**n
    F = k**2/(k**2 + (a/L)**2)
    return 1 + b2*A*F

def solve(k, b2, L, n, tau_Gyr, xi, mode='telegraph', a_ini=1e-3, amp=1.0):
    """y = [delta, d delta/d lna, X, dX/dlna]; time variable ln a; t-derivative = H d/dlna."""
    tau_H0 = tau_Gyr*H0_per_Gyr     # tau in units of 1/H0
    def rhs(lna, y):
        a = np.exp(lna); Ea = E(a); Om = Om0*a**-3/Ea**2
        d, dp, X, Xp = y
        dlnE = -1.5*Om
        Xs = (mu_static(k, a, b2, L, n) - 1)*d
        if mode == 'static':
            Xeff = Xs; dXp = 0.0; Xpn = 0.0
        else:
            Xeff = X
            if mode == 'telegraph':
                Om2 = 1 + (k*xi/a)**2 - b2
                # tau^2 Xtt + 2 tau Xt + Om2 (X - Xs) = 0, with Xt = H X', Xtt = H^2 X'' + H H' X'
                Hh = Ea  # H/H0
                Xtt = (-2*tau_H0*Hh*Xp - Om2*(X - Xs))/tau_H0**2
                dXp = (Xtt - Hh*Hh*dlnE*Xp)/Hh**2
                Xpn = Xp
            else:  # first-order lag: tau Xt = Xs - X
                Xpn = (Xs - X)/(tau_H0*Ea); dXp = 0.0
        ddp = -(2 + dlnE)*dp + 1.5*Om*(d + Xeff)
        return [dp, ddp, Xpn, dXp]
    d0 = amp*a_ini
    X0 = (mu_static(k, a_ini, b2, L, n) - 1)*d0
    sol = solve_ivp(rhs, [np.log(a_ini), 0.0], [d0, d0, X0, X0], method='LSODA',
                    rtol=1e-10, atol=1e-14*amp, dense_output=True)
    return sol

def growth_obs(sol, z):
    lna = -np.log(1 + z)
    d, dp = sol.sol(lna)[:2]
    return d, dp/d   # delta, f

if __name__ == '__main__':
    out = {'equivalence': [], 'scan': []}
    # ---- equivalence: mu_eff independent of initial amplitude
    for amp in (1.0, 37.0):
        s = solve(0.2, 0.01, 2.0, 0.0, 1.0, 2.0, 'telegraph', amp=amp)
        lna = -np.log(1.5)
        d, dp, X, Xp = s.sol(lna)
        out['equivalence'].append(dict(amp=amp, mu_eff=float(1 + X/d)))
    print('Equivalence check mu_eff(k=0.2, z=0.5) for two initial amplitudes:',
          [round(e['mu_eff'], 12) for e in out['equivalence']])

    zs = [0.0, 0.5, 1.0]
    for n in (0.0, 1.0):
        for tau in (0.1, 0.3, 1.0, 3.0, 10.0):
            for k in (0.05, 0.1, 0.3, 0.5, 1.0):
                b2, L, xi = 0.01, 2.0, 2.0
                s0 = solve(k, 0.0, L, n, tau, xi, 'static')
                ss = solve(k, b2, L, n, tau, xi, 'static')
                st = solve(k, b2, L, n, tau, xi, 'telegraph')
                sl = solve(k, b2, L, n, tau, xi, 'lag')
                row = dict(n=n, tau_Gyr=tau, k=k)
                for z in zs:
                    d0, f0 = growth_obs(s0, z); dS, fS = growth_obs(ss, z)
                    dT, fT = growth_obs(st, z); dL, fL = growth_obs(sl, z)
                    sig = lambda d, f: d*f    # f sigma8 proxy at fixed k (ratio quantities)
                    mg = sig(dS, fS)/sig(d0, f0) - 1
                    row[f'z{z}'] = dict(dfs8_static=float(mg),
                                        dfs8_mem_tel=float(sig(dT, fT)/sig(dS, fS) - 1),
                                        dfs8_mem_lag=float(sig(dL, fL)/sig(dS, fS) - 1),
                                        dP_static=float((dS/d0)**2 - 1),
                                        dP_mem_tel=float((dT/dS)**2 - 1),
                                        dP_mem_lag=float((dL/dS)**2 - 1))
                out['scan'].append(row)
                r = row['z0.0']
                print(f'n={n:.0f} tau={tau:5.1f} Gyr k={k:4.2f}: MG dP={100*r["dP_static"]:+.3f}% | memory (telegraph kernel) dP={100*r["dP_mem_tel"]:+.5f}%, '
                      f'dfs8={100*r["dfs8_mem_tel"]:+.5f}% | (first-order lag bound) dP={100*r["dP_mem_lag"]:+.4f}%, dfs8={100*r["dfs8_mem_lag"]:+.4f}%')
    out['tau_H0_per_Gyr'] = H0_per_Gyr
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_memory_qsa.json'), 'w'), indent=1)
