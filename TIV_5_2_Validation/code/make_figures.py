"""Figures for the red-team report (reads results_*.json produced by the pipeline)."""
import json, os, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, 'figures'); os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'font.size': 10, 'axes.grid': True, 'grid.alpha': 0.3})
J = lambda f: json.load(open(os.path.join(HERE, f)))

def prof_rows(main, ext=None):
    d = J(main); rows = d['rows']; base = rows[0]
    allr = [r for r in rows[1:] if r['eta'] == 0]
    if ext and os.path.exists(os.path.join(HERE, ext)):
        allr += J(ext)
    allr = sorted(allr, key=lambda r: r['beta2'])
    return base, allr

# --- Fig 1: real data profile
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2), constrained_layout=True)
sets = [('results_profile_fast_smooth0.02.json', 'results_profile_extend_s002.json', 'C3', 'late onset a_on=0.02 (z≈50)'),
        ('results_profile_fast_smooth0.1.json', None, 'C1', 'late onset a_on=0.1 (z≈9)'),
        ('results_profile_fast_n1.json', 'results_profile_extend_n1.json', 'C0', 'n=1: β_I² ∝ Ω_DE(a)')]
for main, ext, c, lab in sets:
    if not os.path.exists(os.path.join(HERE, main)):
        continue
    base, rr = prof_rows(main, ext)
    b = [0.0] + [np.sqrt(r['beta2']) for r in rr]
    y = [0.0] + [r['chi2_prof'] - base['chi2_prof'] for r in rr]
    ax[0].plot(b, y, 'o-', color=c, label=lab)
ax[0].axhline(0, color='k', lw=0.6); ax[0].axvline(0.1, color='gray', ls=':', lw=1); ax[0].set_ylim(-4, 16); ax[0].set_xlim(-0.02, 1.15)
ax[0].axhspan(-4, 4 - 2.4, color='green', alpha=0.07)
ax[0].text(0.105, 14, 'pilot β_I=0.1', fontsize=8, color='gray'); ax[0].text(0.45, 2.0, 'Δχ² < 4 from best fit (≈2σ)', fontsize=8, color='green')
ax[0].set_xlabel('β_I'); ax[0].set_ylabel('Δχ² (profiled over lnA_s, ω_c, A_planck) vs ΛCDM')
ax[0].set_title('Planck18 lensing + plik-lite TTTEEE + eBOSS DR16 (real data)', fontsize=10)
ax[0].legend(fontsize=8)
main, ext = 'results_profile_fast_smooth0.02.json', 'results_profile_extend_s002.json'
if os.path.exists(os.path.join(HERE, main)):
    base, rr = prof_rows(main, ext)
    b = [np.sqrt(r['beta2']) for r in rr]
    keys = [('planck_2018_lensing.native', 'Planck lensing'), ('planck_2018_highl_plik.TTTEEE_lite_native', 'plik-lite TTTEEE'),
            ('bao.sdss_dr16_baoplus_lrg', 'eBOSS LRG (BAO+fσ8)'), ('bao.sdss_dr16_baoplus_qso', 'eBOSS QSO (BAO+fσ8)')]
    for k, lab in keys:
        ax[1].plot(b, [r['breakdown'][k] - base['breakdown'][k] for r in rr], 'o-', label=lab)
    ax[1].axhline(0, color='k', lw=0.6)
    ax[1].set_xlabel('β_I'); ax[1].set_ylabel('Δχ² per likelihood'); ax[1].legend(fontsize=8)
    ax[1].set_title('Which data pull where (a_on=0.02)', fontsize=10)
fig.savefig(os.path.join(FIG, 'fig1_real_data_profile.png'), dpi=150)

# --- Fig 2: signal sizes vs paper claims
fig, ax = plt.subplots(figsize=(6.8, 4.2), constrained_layout=True)
sm = [r for r in J('results_pilot_signal_smooth.json') if r['eta'] == 0]
ax.plot([r['beta_I'] for r in sm], [100*r['dfs8'][1] for r in sm], 'o-', color='C3', label='Δfσ8(z=0.5), late onset')
ax.plot([r['beta_I'] for r in sm], [100*r['dCpp'][1] for r in sm], 's--', color='C3', label='ΔC_L^φφ(400), late onset')
n1 = [r for r in J('results_pilot_signal.json')['rows'] if r['n'] == 1.0 and r['eta'] == 0]
ax.plot([r['beta_I'] for r in n1], [100*r['dfs8_z05'] for r in n1], 'o-', color='C0', label='Δfσ8(z=0.5), n=1')
ax.plot([r['beta_I'] for r in n1], [100*r['dCpp_L400'] for r in n1], 's--', color='C0', label='ΔC_L^φφ(400), n=1')
ax.axhspan(3, 7, color='gray', alpha=0.2, label='TIV 5.2 claim Δfσ8 3–7% (β_I≈0.1)')
ax.set_yscale('log'); ax.set_xlabel('β_I'); ax.set_ylabel('effect [%]'); ax.legend(fontsize=7)
ax.set_title('MGCAMB-TIV: signal size set by the unspecified β_I(a)', fontsize=10)
fig.savefig(os.path.join(FIG, 'fig2_signal_size.png'), dpi=150)

# --- Fig 3: memory effect
ao = J('results_memory_aon_dependence.json'); ic = J('results_memory_ic_sensitivity.json')
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.2), constrained_layout=True)
mk = {0.02: 'o', 0.05: 's', 0.1: '^', 0.2: 'D'}
for tau, c in ((0.3, 'C1'), (1.0, 'C2')):
    for aon in (0.02, 0.05, 0.1, 0.2):
        rr = [r for r in ao if r['tau'] == tau and r['a_on'] == aon]
        ax[0].plot([r['k'] for r in rr], [-100*r['frac_of_MG'] for r in rr], marker=mk[aon], color=c, ls='-',
                   label=f'τ_I={tau} Gyr' if aon == 0.02 else None, alpha=0.85)
ax[0].set_xscale('log'); ax[0].set_xlabel('k [h/Mpc]'); ax[0].set_ylabel('MG enhancement removed by memory [%] (z=0.5)')
ax[0].set_title('Memory: robust scale-dependent suppression (β_I=0.1; markers = onset a_on 0.02/0.05/0.1/0.2)', fontsize=9)
ax[0].legend(fontsize=8)
for tau, k, c in ((0.3, 0.05, 'C1'), (1.0, 0.05, 'C2'), (1.0, 0.3, 'C3')):
    rr = [r for r in ic if r['n'] == 0.0 and r['tau'] == tau and r['k'] == k]
    ax[1].plot([r['a_ini'] for r in rr], [100*r['dP_mem'] for r in rr], 'o-', color=c, label=f'abrupt onset, τ={tau} Gyr, k={k}')
ax[1].set_xscale('log'); ax[1].set_xlabel('abrupt switch-on scale factor'); ax[1].set_ylabel('ΔP/P from memory [%]')
ax[1].set_title('Abrupt early onset: result set by unspecified initial data', fontsize=9); ax[1].legend(fontsize=8)
fig.savefig(os.path.join(FIG, 'fig3_memory.png'), dpi=150)
print('figures written to', FIG)
