#!/usr/bin/env python3
"""Patch MGCAMB: implement the TIV 5.2 eq.(8) parameterization in the empty
user slot mugamma_par == 4 (pure_MG_flag = 1, mu-gamma).

    mu(k,a)    = 1 + B1 * A(a) * F(k,a)
    gamma(k,a) = 1 - B2 * A(a) * F(k,a)
    F(k,a)     = X / (X + a^2),  X = lambda1_2 * k^2   (= k^2/(k^2 + kstar^2),
                                                         kstar = a / L, L^2 = lambda1_2 [Mpc^2])
    A(a)       = (Omega_DE(a) / Omega_DE,0)^ss          (ss > 0)
               = 1/(1+(a_on/a)^4), a_on = -ss                (ss < 0: smooth late onset)
               = 1                                           (ss = 0: abrupt at GRtrans -- NOT recommended, see audit)

Parameter mapping (TIV 5.2 notation):
    B1 = beta_I^2, B2 = eta_I, lambda1_2 = (xi_I^2 + c_I^2 tau_I^2) in Mpc^2 (physical, const),
    ss = n (time-dependence exponent of the amplitude; declared phenomenological choice).

Conformal-time derivatives (dot = d/d tau, H = adotoa):
    Fdot = -2 H F (1 - F)
    Adot = ss * A * OmegaDEdot / OmegaDE
"""
import re
import sys

path = sys.argv[1]
src = open(path).read()
orig = src

helpers = r'''
    ! ===================== TIV 5.2 eq.(8) helpers (mugamma_par == 4) =====================
    function TIV_F( a, mg_cache )
        implicit none
        real(dl) :: a, TIV_F, X
        type(MGCAMB_timestep_cache), intent(in) :: mg_cache
        X = lambda1_2 * mg_cache%k2
        TIV_F = X / (X + a**2)
    end function TIV_F

    function TIV_Fdot( a, mg_cache )
        implicit none
        real(dl) :: a, TIV_Fdot, F
        type(MGCAMB_timestep_cache), intent(in) :: mg_cache
        F = TIV_F( a, mg_cache )
        TIV_Fdot = -2._dl * mg_cache%adotoa * F * (1._dl - F)
    end function TIV_Fdot

    function TIV_amp( a, mg_par_cache, mg_cache )
        implicit none
        real(dl) :: a, TIV_amp, om
        type(MGCAMB_timestep_cache),  intent(in) :: mg_cache
        type(MGCAMB_parameter_cache), intent(in) :: mg_par_cache
        if ( ss == 0._dl ) then
            TIV_amp = 1._dl
        else if ( ss < 0._dl ) then
            ! smooth late-time onset: A = 1/(1+(a_on/a)^4), a_on = -ss
            TIV_amp = 1._dl / (1._dl + (-ss/a)**4)
        else
            om = mg_cache%grhov_t / 3._dl / mg_cache%adotoa**2
            TIV_amp = (om / mg_par_cache%omegav)**ss
        end if
    end function TIV_amp

    function TIV_ampdot( a, mg_par_cache, mg_cache )
        implicit none
        real(dl) :: a, TIV_ampdot, om, omdot
        type(MGCAMB_timestep_cache),  intent(in) :: mg_cache
        type(MGCAMB_parameter_cache), intent(in) :: mg_par_cache
        if ( ss == 0._dl ) then
            TIV_ampdot = 0._dl
        else if ( ss < 0._dl ) then
            om = 1._dl / (1._dl + (-ss/a)**4)
            TIV_ampdot = 4._dl * mg_cache%adotoa * om * (1._dl - om)
        else
            om = mg_cache%grhov_t / 3._dl / mg_cache%adotoa**2
            omdot = -(mg_cache%grhov_t+3._dl*mg_cache%gpresv_t)/3._dl/mg_cache%adotoa &
                    & - 2._dl*mg_cache%Hdot/3._dl/mg_cache%adotoa**3*mg_cache%grhov_t
            TIV_ampdot = ss * (om / mg_par_cache%omegav)**ss * omdot / om
        end if
    end function TIV_ampdot
    ! =====================================================================================
'''

mu_new = ('MGCAMB_Mu = 1._dl + B1 * TIV_amp(a, mg_par_cache, mg_cache) * TIV_F(a, mg_cache)  ! TIV')
mudot_new = ('MGCAMB_Mudot = B1 * ( TIV_ampdot(a, mg_par_cache, mg_cache) * TIV_F(a, mg_cache) &\n'
             '                        & + TIV_amp(a, mg_par_cache, mg_cache) * TIV_Fdot(a, mg_cache) )  ! TIV')
ga_new = ('MGCAMB_Gamma = 1._dl - B2 * TIV_amp(a, mg_par_cache, mg_cache) * TIV_F(a, mg_cache)  ! TIV')
gadot_new = ('MGCAMB_Gammadot = -B2 * ( TIV_ampdot(a, mg_par_cache, mg_cache) * TIV_F(a, mg_cache) &\n'
             '                        & + TIV_amp(a, mg_par_cache, mg_cache) * TIV_Fdot(a, mg_cache) )  ! TIV')


def sub_slot(text, fname, old_rhs, new_line):
    """Within function fname, replace 'mugamma_par == 4) then <ws> NAME = old' (all copies)."""
    start = text.index(f'function {fname}(')
    end = text.index(f'end function {fname}', start)
    body = text[start:end]
    pat = re.compile(r'(mugamma_par == 4 \) then\s*\n\s*)' + re.escape(old_rhs))
    body2, n = pat.subn(lambda m: m.group(1) + new_line, body)
    if n == 0:
        raise SystemExit(f'no slot found in {fname}')
    print(f'{fname}: patched {n} slot(s)')
    return text[:start] + body2 + text[end:]


src = sub_slot(src, 'MGCAMB_Mu', 'MGCAMB_Mu = 1._dl', mu_new)
src = sub_slot(src, 'MGCAMB_Mudot', 'MGCAMB_Mudot = 0._dl', mudot_new)
src = sub_slot(src, 'MGCAMB_Gamma', 'MGCAMB_Gamma = 1._dl', ga_new)
src = sub_slot(src, 'MGCAMB_Gammadot', 'MGCAMB_Gammadot = 0._dl', gadot_new)

# insert helper functions right before the mu(a,k) function comment block
anchor = '    !-----------------------------------------------\n    !> mu(a,k) function'
assert anchor in src, 'anchor not found'
src = src.replace(anchor, helpers + '\n' + anchor, 1)

if src == orig:
    raise SystemExit('nothing changed')
open(path, 'w').write(src)
print('patched', path)
