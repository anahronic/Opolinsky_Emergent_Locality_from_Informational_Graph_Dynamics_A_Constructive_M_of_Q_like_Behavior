"""Independent symbolic/numerical checks for the red-team audit (SymPy + SciPy).

C1  Covariant reading of eq.(4): coefficients of the principal part.
C2  Mori-Zwanzig: (a) gradient expansion of the memory term; (b) exact telegraph
    from a single exponential kernel; (c) numerical comparison with the agent's tau_I.
C3  Healthy window alpha<0 <=> integrating out a healthy heavy scalar of mass 1/xi_I.
C4  TIV eq.(8) (static) == Bertschinger-Zukin form with s=-2; relation to Yukawa
    scalar-tensor (Horndeski) gamma.
"""
import json, os
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

res = {}

# ---------------- C1 ----------------
t, tau, cI2, H, k, a = sp.symbols('t tau c_I2 H k a', positive=True)
I = sp.Function('I')(t)
box_I = -sp.diff(I, t, 2) - 3*H*sp.diff(I, t) - k**2/a**2*I     # Fourier, signature (-+++)
eq = sp.expand(tau*sp.diff(I, t, 2) + sp.diff(I, t) - cI2*box_I)   # LHS - RHS (V'=0)
A = sp.simplify(eq.coeff(sp.diff(I, t, 2)))
B = sp.simplify(eq.coeff(sp.diff(I, t)))
C = sp.simplify(eq.coeff(I))
print('C1: covariant eq.(4):  A*Iddot + B*Idot + C*I = -V\'')
print('    A =', A, '   B =', B, '   C =', C)
print('    agent claimed A = 1 + tau*cI^2, B = 1 + 3*tau*cI^2*H  -> WRONG')
ceff2 = sp.simplify(cI2/A)
print('    signal speed^2 = cI2/A =', ceff2, ' (<1 for any tau>0: subluminal automatically)')
num = {tau: 0.5, cI2: 0.36}
res['C1'] = dict(A=str(A), B=str(B), C=str(C), ceff2_correct=float(ceff2.subs(num)),
                 ceff2_agent=0.36/(1+0.5*0.36),
                 note='dimensional consistency requires [c_I^2] = time (diffusivity) in eq.(4)')
print(f'    numeric (tau=0.5, cI^2=0.36): correct c_eff^2={res["C1"]["ceff2_correct"]:.4f}; '
      f'agent {res["C1"]["ceff2_agent"]:.4f}')

# ---------------- C2 ----------------
g1, g2, m1, m2, g0, s = sp.symbols('g1 g2 mu1 mu2 gamma0 s', positive=True)
# (a) gradient expansion: int_0^inf M(s) phi(t-s) ds, M = sum g^2 e^{-mu s}
#     phi(t-s) = phi - s phi' + s^2/2 phi'' ...
k0 = sp.integrate(g1**2*sp.exp(-m1*s), (s, 0, sp.oo))
k1 = sp.integrate(s*g1**2*sp.exp(-m1*s), (s, 0, sp.oo))
k2 = sp.integrate(s**2/2*g1**2*sp.exp(-m1*s), (s, 0, sp.oo))
print('\nC2a: memory term ~ k0*phi - k1*phidot + k2*phiddot; per mode k0, k1, k2 =', k0, k1, k2)
print('     => phidot = -(g0+k0) phi + k1 phidot - k2 phiddot  =>  k2 phiddot + (1-k1) phidot + (g0+k0) phi = 0')
print('     => tau_I = k2/(1-k1) = sum g^2/mu^3 / (1 - sum g^2/mu^2); agent used tau_I = sum g^2/mu^2 (= k1) -> WRONG')
# (b) single exponential mode: exact telegraph
ph, ch = sp.Function('phi')(t), sp.Function('chi')(t)
g, mu = sp.symbols('g mu', positive=True)
# phi' = -g0 phi - g chi ; chi' = -mu chi + g phi ; eliminate chi
chi_expr = (-sp.diff(ph, t) - g0*ph)/g
eq2 = sp.simplify(sp.diff(chi_expr, t) - (-mu*chi_expr + g*ph))
eq2 = sp.expand(-g*eq2)
cA = sp.simplify(eq2.coeff(sp.diff(ph, t, 2))); cB = sp.simplify(eq2.coeff(sp.diff(ph, t))); cC = sp.simplify(eq2.coeff(ph))
print('C2b: single mode exact ODE:', cA, "* phi'' +", cB, "* phi' +", cC, '* phi = 0')
print('     => EXACT telegraph with tau_I = 1/(mu+gamma0), Gamma = (mu*gamma0+g^2)/(mu+gamma0)  (Cattaneo/Maxwell memory)')
res['C2'] = dict(gradient_tau_I='sum g^2/mu^3 / (1 - sum g^2/mu^2)',
                 single_mode_exact='tau_I = 1/(mu+gamma0); Gamma = (mu gamma0 + g^2)/(mu+gamma0)')
# (c) numerics with the agent's parameters
gv, muv, g0v = np.array([0.8, 0.5]), np.array([6.0, 12.0]), 0.05
Amat = np.zeros((3, 3)); Amat[0, 0] = -g0v; Amat[0, 1:] = -gv; Amat[1:, 0] = gv; Amat[1:, 1:] = -np.diag(muv)
ev = np.sort(np.linalg.eigvals(Amat).real)
k0n, k1n, k2n = np.sum(gv**2/muv), np.sum(gv**2/muv**2), np.sum(gv**2/muv**3)
tau_agent = k1n
lam_agent = np.sort(np.roots([tau_agent, 1.0, g0v + k0n]).real)
tau_ok = k2n/(1 - k1n)
lam_ok = np.sort(np.roots([tau_ok, 1.0, (g0v + k0n)/(1 - k1n)]).real)
print(f'C2c: true eigenvalues {ev}; slow mode {ev[-1]:.5f}')
print(f'     agent telegraph (tau={tau_agent:.5f}): roots {lam_agent}  slow err {abs(lam_agent[-1]-ev[-1])/abs(ev[-1]):.2%}; fast root spurious')
print(f'     corrected gradient telegraph (tau={tau_ok:.5f}): roots {lam_ok}  slow err {abs(lam_ok[-1]-ev[-1])/abs(ev[-1]):.3%}')
# single mode exact check
g_, mu_, g0_ = 0.8, 6.0, 0.05
A1 = np.array([[-g0_, -g_], [g_, -mu_]])
ev1 = np.sort(np.linalg.eigvals(A1).real)
tl = np.sort(np.roots([1/(mu_+g0_), 1.0, (mu_*g0_+g_**2)/(mu_+g0_)]).real)
print(f'     single mode: eigenvalues {ev1} vs telegraph roots {tl} (exact: max diff {np.max(abs(ev1-tl)):.1e})')
res['C2']['numeric'] = dict(true_eigs=ev.tolist(), agent_roots=lam_agent.tolist(), corrected_roots=lam_ok.tolist(),
                            single_mode_eigs=ev1.tolist(), single_mode_telegraph=tl.tolist())

# ---------------- C3 ----------------
S, Z, m2, al, xi, c2, M2 = sp.symbols('s Z m2 alpha xi c2 M2', real=True)
K_tiv = Z*S - m2 - al/(xi**2*(1 - xi**2*S))
# heavy healthy field chi with inverse propagator (s - M^2) and mixing c: K_eff = Z s - m^2 - c^2/(s - M^2)  [mostly-minus s = p^2]
K_heavy = Z*S - m2 - c2/(S - M2)
sol = sp.solve(sp.Eq(sp.simplify(K_tiv - K_heavy).subs(M2, 1/xi**2), 0), c2)
print('\nC3: matching to a healthy heavy field (M^2 = 1/xi^2): c^2 =', sp.simplify(sol[0]))
print('    c^2 > 0 (real mixing, positive-norm heavy state) <=> alpha < 0 : the healthy window sign is the UV-natural one')
res['C3'] = dict(c2=str(sp.simplify(sol[0])), statement='alpha<0 <=> F arises from integrating out a positive-norm scalar of mass 1/xi_I with real linear mixing')

# ---------------- C4 ----------------
kk, Ls, aa, b2, et = sp.symbols('k L a beta2 eta', positive=True)
F = kk**2/(kk**2 + aa**2/Ls**2)
mu_tiv = 1 + b2*F
B1, lam2, ss_ = 1 + b2, Ls**2, -2
mu_bz = (1 + B1*lam2*kk**2*aa**ss_)/(1 + lam2*kk**2*aa**ss_)
print('\nC4: TIV mu - BZ(B1=1+beta^2, lambda^2=L^2, s=-2) =', sp.simplify(mu_tiv - mu_bz))
gam_tiv = 1 - et*F
gam_bz = (1 + (1 - et)*lam2*kk**2*aa**ss_)/(1 + lam2*kk**2*aa**ss_)
print('    TIV gamma - BZ(B2=1-eta, same lambda, s=-2) =', sp.simplify(gam_tiv - gam_bz))
gam_st = (1 - b2*F)/(1 + b2*F)    # Yukawa scalar-tensor (Jordan frame), beta_I^2 = 2 beta_c^2
print('    Yukawa scalar-tensor gamma = (1-beta^2 F)/(1+beta^2 F); large-k slip 1-gamma ->', sp.limit(1 - gam_st, kk, sp.oo),
      '~ 2 beta^2 for small beta^2  (TIV eta_I is free; ST fixes eta ~ 2 beta_I^2)')
res['C4'] = dict(mu_identity='TIV mu == BZ(B1=1+beta_I^2, lambda1^2=L^2, s=-2) exactly',
                 gamma_identity='TIV gamma == BZ(B2=1-eta_I, lambda2^2=L^2, s=-2) exactly',
                 yukawa_ST='mu identical; gamma_ST=(1-b2 F)/(1+b2 F): TIV with eta=2b2/(1+b2) differs only by an O(beta^2) knee shift in gamma')
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_math_redteam.json'), 'w'), indent=1)
print('\nsaved results_math_redteam.json')
