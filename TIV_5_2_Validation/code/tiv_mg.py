"""Common helpers for the corrected Route-B TIV pipeline (MGCAMB-TIV + independent QSA).

Units (declared, fixing defect D-F1 of the audit):
  * k in h/Mpc for user-facing inputs, converted to 1/Mpc for (MG)CAMB.
  * L_I^2 = xi_I^2 + (c_I c tau_I)^2, physical length, constant;
    xi_I in h^-1 Mpc, tau_I in Gyr, c_I dimensionless (fraction of c).
  * kstar(a) = a / L_I (comoving), i.e. TIV 5.2 eq. (8).
  * mu = 1 + beta_I^2 A(a) F, gamma = 1 - eta_I A(a) F, F = k^2/(k^2+kstar^2),
    A(a) = (Omega_DE(a)/Omega_DE0)^n  (n=1 baseline: modification switched on with DE).
"""
import numpy as np

# Planck 2018 TT,TE,EE+lowE+lensing best-fit-like parameters (Table 2, col. 5 means)
PLANCK18 = dict(H0=67.36, ombh2=0.02237, omch2=0.1200, mnu=0.06, omk=0.0,
                tau=0.0544, As=2.100e-9, ns=0.9649)

C_MPC_PER_GYR = 306.601394  # c * 1 Gyr in Mpc


def L_I_hMpc(xi_hMpc, tau_Gyr, cI, h):
    """Total coherence length entering kstar, in h^-1 Mpc."""
    Ltau = cI * C_MPC_PER_GYR * tau_Gyr * h  # Mpc -> h^-1 Mpc
    return np.sqrt(xi_hMpc**2 + Ltau**2)


def make_pars(camb, model='lcdm', beta2=0.0, eta=0.0, L_hMpc=3.0, n=1.0,
              cosmo=None, kmax=5.0, lmax=2500, redshifts=(0.0,), lens=True,
              nonlinear=False, extra=None):
    cosmo = dict(PLANCK18, **(cosmo or {}))
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=cosmo['H0'], ombh2=cosmo['ombh2'], omch2=cosmo['omch2'],
                       mnu=cosmo['mnu'], omk=cosmo['omk'], tau=cosmo['tau'])
    pars.InitPower.set_params(As=cosmo['As'], ns=cosmo['ns'])
    pars.set_for_lmax(lmax, lens_potential_accuracy=1 if lens else 0)
    pars.set_matter_power(redshifts=list(redshifts), kmax=kmax, nonlinear=nonlinear)
    h = cosmo['H0'] / 100.0
    if model == 'lcdm':
        pars.set_mgparams(MG_flag=0)
    elif model == 'tiv':
        L_Mpc = L_hMpc / h
        pars.set_mgparams(MG_flag=1, pure_MG_flag=1, mugamma_par=4, GRtrans=0.001,
                          B1=beta2, B2=eta, lambda1_2=L_Mpc**2, ss=n)
    elif model == 'bz':
        e = dict(extra)
        pars.set_mgparams(MG_flag=1, pure_MG_flag=1, mugamma_par=1, GRtrans=0.001, **e)
    else:
        raise ValueError(model)
    return pars


def mu_gamma_tiv(k_hMpc, a, beta2, eta, L_hMpc, n, Om0=0.3138):
    """Analytic TIV mu, gamma for the QSA pipeline (flat LCDM background)."""
    OL0 = 1.0 - Om0
    E2 = Om0 * a**-3 + OL0
    ODE = OL0 / E2
    A = (ODE / OL0)**n
    F = k_hMpc**2 / (k_hMpc**2 + (a / L_hMpc)**2)
    return 1.0 + beta2 * A * F, 1.0 - eta * A * F
