# TIV 5.2 — independent validation and red-team audit (November 2026)

This folder contains an independent check of the cosmology sector of the Theory of the Informational Universe, version 5.2 ([`../TIV_v5_2.pdf`](../TIV_v5_2.pdf)). It also contains a red-team audit of an earlier AI-agent validation package of the same theory.

The full report is in Russian: [`RED_TEAM_AUDIT_RU.md`](RED_TEAM_AUDIT_RU.md). A Russian overview with the full readiness checklist is in [`README_RU.md`](README_RU.md). The conclusions and the checklist of remaining work are also summarised in English in the [main README](../README.md#-tiv-52--independent-validation-and-red-team-audit-nov-2026).

## Model tested

Eq. (8) of TIV 5.2, in the μ–γ parameterisation (Newtonian gauge, γ = Φ/Ψ):

    μ(k,a) = 1 + β_I² A(a) F(k,a),   γ(k,a) = 1 − η_I A(a) F(k,a),
    F = k² / (k² + a²/L_I²),          L_I² = ξ_I² + (c_I c τ_I)².

The paper does not specify the time dependence A(a). Three readings were implemented:

- `n=1`: A = Ω_DE(a)/Ω_DE,0;
- `late`: A = 1/(1 + (a_on/a)⁴) with a_on = 0.02 or 0.1 (a constant β_I in the late Universe, smooth onset);
- an abrupt switch-on. This reading is numerically unreliable in MGCAMB and was not used for any result.

## Contents

| Path | What |
|---|---|
| `RED_TEAM_AUDIT_RU.md` | Main report: audit of gates G1–G7, new results, next steps; §9 covers the Feb 2026 hi_CLASS run in `../Test TIU/` |
| `README_RU.md` | Russian overview and readiness checklist |
| `code/` | All scripts: the MGCAMB patch, validation, real-data profiles, forecasts, memory solver, micro-model, symbolic checks |
| `results/` | JSON outputs and logs of every run quoted in the report |
| `figures/` | `fig1_real_data_profile.png`, `fig2_signal_size.png`, `fig3_memory.png` |
| `mgcamb_patch/` | `mgcamb_tiv.diff`, the upstream commits used (MGCAMB, hi_class, bao_data), `pip freeze`, toolchain |
| `paper/` | `TIV_EFT_PAPER_v2.tex/.bib/.pdf` (a corrected draft built with pdflatex) and the agent's draft, compiled |
| `audited_agent_archive/` | The audited agent package, unchanged (SHA-256 `f42789fb3e830060f1cf28d2bbb7ff6c6387633cab1dc697af73e63558eb2618`) |

## Key numbers

**Validation of MGCAMB-TIV**
- GR limit (β = η = 0): C_ℓ^TT agrees to 1·10⁻⁶ and σ8, fσ8 to 1·10⁻⁶.
- An independent quasi-static solver agrees to 1–3 % of the effect at k ≤ 0.5 h/Mpc.
- CLASS and CAMB agree to 0.2 % in ΛCDM.

**Real data** (Planck 2018 lensing + Planck 2018 high-ℓ TTTEEE plik-lite + SDSS/eBOSS DR16 BAO/RSD, profiled over ln A_s, ω_c and A_planck):
- The pilot value β_I = 0.1 is allowed. Δχ² relative to ΛCDM is −1.83 for onset at z ≈ 50 and −0.85 for onset at z ≈ 9.
- Δχ² = 4 limits: β_I ≲ 0.20 for onset at z ≈ 50, and β_I ≲ 1.0 for A ∝ Ω_DE.
- The data show no significant preference for β_I > 0.

**Signal size at β_I = 0.1** (late reading): Δfσ8(z=0.5) = +1.7 %, ΔP(k=0.3) = +3.2 %, ΔC_L^φφ(L=400) = +3.1 %. With A ∝ Ω_DE every effect is 20–30 times smaller.

**Stage-IV forecast**
- Against ΛCDM and k-essence: Δχ² ≈ 5 at the pilot value.
- Against Yukawa scalar–tensor theory: Δχ² ≤ 1.2, so the two are degenerate.

**Memory τ_I:** for τ_I = 0.3–1 Gyr, memory removes 34–77 % (k = 0.05), 15–53 % (k = 0.1) and 2–17 % (k = 0.3 h/Mpc) of the modified-gravity enhancement.

**ISW × galaxies:** S/N of the TIV−ΛCDM difference ≈ 0.04.

## Reproduction (summary; details in §8 of the report)

```bash
# Linux / WSL Ubuntu 22.04 with gfortran >= 9
git clone --recursive https://github.com/sfu-cosmo/MGCAMB.git && cd MGCAMB
cp fortran/mgcamb.f90 fortran/mgcamb.f90.orig
python3 <this folder>/code/patch_mgcamb_tiv.py fortran/mgcamb.f90   # fills the mugamma_par = 4 user slot
python3 -m venv ~/venv && . ~/venv/bin/activate && pip install -e . cobaya
cobaya-install planck_2018_lensing.native planck_2018_highl_plik.TTTEEE_lite_native \
               bao.sdss_dr16_baoplus_lrg bao.sdss_dr16_baoplus_qso -p ~/packages
cd <this folder>/code
python validate_mgcamb_tiv.py                     # GR limit, QSA comparison
python validate_smooth_onset.py                   # smooth onset vs QSA
python pilot_signal_smooth.py                     # signal-size table
TIV_N0=-0.02 python real_data_profile_fast.py 0.001 smooth0.02   # real-data profile
python forecast_competitors.py late_b0.1_eta0     # Stage-IV forecast vs competitors
python memory_qsa.py; python memory_aon_check.py  # memory tau_I (any Python with scipy)
python math_redteam_checks.py                     # symbolic checks (SymPy)
```

Parameter mapping inside MGCAMB: `B1 = β_I²`, `B2 = η_I`, `lambda1_2 = (L_I [h⁻¹Mpc] / h)²` in Mpc², and `ss = n` (n < 0 selects the smooth late onset with a_on = −n). See `code/tiv_mg.py`.

## Data and licences

Planck and eBOSS likelihood data are not included. They are public and are downloaded with `cobaya-install`.

MGCAMB, CAMB, hi_class and Cobaya are third-party codes distributed under their own licences. The patch in `mgcamb_patch/` and `code/patch_mgcamb_tiv.py` modifies MGCAMB and is offered under MGCAMB's licence terms. All other material in this folder follows the repository licence (CC BY-NC-SA 4.0).
