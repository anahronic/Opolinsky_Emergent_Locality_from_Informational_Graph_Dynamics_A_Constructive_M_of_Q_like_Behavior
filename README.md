
# Emergent Locality from Informational Graph Dynamics

This repository contains the LaTeX source, Python simulation code, and supporting materials for the research project:

**"Emergent Locality from Informational Graph Dynamics: A Constructive Model of Quantum-like Behavior"** by *Igor Opolinsky, ChatGPT, Gemini (2025)*

---

## 🧠 Summary

We propose a model in which quantum-like behavior and notions of locality emerge from the evolution of a fully connected graph of informational interactions. Each node in the graph carries an internal state vector (`σ_i ∈ ℝ^d`), and each directed edge `K(i,j)` describes the strength of informational flow from node `j` to node `i`.

The model incorporates:
- **Hebbian-type plasticity** in the connectivity matrix,
- **Nonlinear normalization dynamics** of internal states,
- **Emergence of locality** and "particles" without predefined geometry.

Simulations demonstrate:
- Stable clusters (interpreted as "particles"),
- Disconnected regions (interpreted as "vacuum"),
- Probabilistic effects under partial observation (suggesting emergence of a Born-rule-like behavior).

> **Status of the cosmology sector (Nov 2026):** independent validation, the first comparison with real data, and
> the list of work remaining before the calculations go to astronomers are in
> [TIV 5.2 — independent validation and red-team audit](#-tiv-52--independent-validation-and-red-team-audit-nov-2026).

---

## 📁 Repository Structure

```
├── main.tex                            # LaTeX source of the graph dynamics paper
├── Emergent_Locality_...pdf            # Compiled paper (Part I)
├── Informational_Universe_EFT_Unified_Theory_4_0.pdf  # Full theory compilation (Parts I–III)
├── Causal Effective Field Theory for Dark Energy with Coherence.pdf  # Part II standalone
├── README.md                           # This file
├── README_Commercial_Use.txt           # Terms for commercial use
├── LICENSE.txt                         # CC BY-NC-SA 4.0 license
├── Code/                               # Python simulation code (graph dynamics)
├── figures/                            # Simulation output plots
├── informational_DE_hiCLASS_v7.zip     # hi_CLASS dark energy module archive
├── external_pkgs/                      # hi_CLASS addon: configs, source, scripts
│   ├── README.md                       # Addon documentation
│   ├── configs/                        # .ini / .param files for hi_CLASS & MontePython
│   ├── src/                            # C source: idm_model.c/.h, PATCH_GUIDE.md
│   ├── scripts/                        # Build & run scripts
│   └── tools/                          # mu/gamma table generator
├── TIV_v5_2.pdf                        # Theory of the Informational Universe, v5.2 (cosmology sector, eq. 8)
├── ТИВ Полная версия (Рус).md          # Full theory text (Russian)
├── Test TIU/                           # MCMC cosmological test results (Feb 2026), see caveat below
│   ├── RESULTS_CONCLUSION.md           # Summary, interpretation, file guide
│   ├── mcmc/                           # Run metadata: log.param, bestfit, covmat, paramnames
│   ├── plots/                          # 1D & triangle posterior plots
│   └── analysis/                       # TIU vs ΛCDM comparison reports
└── TIV_5_2_Validation/                 # Independent validation + red-team audit (Nov 2026)
    ├── README.md / README_RU.md        # Overview (EN) / overview + readiness checklist (RU)
    ├── RED_TEAM_AUDIT_RU.md            # Full report (Russian)
    ├── code/                           # MGCAMB patch, validation, real-data, forecast, memory scripts
    ├── results/                        # JSON outputs and logs of every quoted run
    ├── figures/                        # Real-data profile, signal size, memory effect
    ├── mgcamb_patch/                   # mgcamb_tiv.diff, upstream commits, environment
    ├── paper/                          # Corrected paper draft v2 (LaTeX + PDF)
    └── audited_agent_archive/          # The audited AI-agent package, unchanged
```

## 📊 TIU Cosmological Test (Part II → Data)

Part II of the unified theory paper proposes a **Causal Effective Field Theory for Dark Energy**
with coherence length L_c and relaxation time τ_I. This EFT was implemented in
[hi_CLASS](https://github.com/miguelzuma/hi_class_public) v3.2.3 and tested against
**Planck 2018 TTTEEE + lowE + lowT** data using MontePython v3.6.1.

### Production Run (Feb 2026)

- **4 parallel MCMC chains, 1.7 million total steps, 390k accepted (22.8%)**
- TIU parameters varied: `tiu_Lc` ∈ [0.5, 4.5], `tiu_beta` ∈ [0.0, 0.3]
- TIU parameters fixed: `tiu_eta` = 0.1, `tiu_tau` = 153.0
- Best-fit: −log L = 1386.26 (vs ΛCDM: 1384.80)
- **Δχ² = +2.92** → comparable fit to ΛCDM
- **ΔAIC = +5.46** → moderate evidence for ΛCDM
- **ΔBIC = +17.14** → strong evidence for ΛCDM (complexity penalty)
- All R̂ ≤ 1.05 ✓ (well converged)

**Conclusion:** TIU is not excluded by Planck data, but the extra parameters are not
justified by improved fit. Standard cosmological parameters (H₀, σ₈) remain consistent
with Planck ΛCDM values. See [`Test TIU/RESULTS_CONCLUSION.md`](Test%20TIU/RESULTS_CONCLUSION.md)
for the full analysis.

> ⚠️ **Caveat (found in the Nov 2026 audit, §9 of [`RED_TEAM_AUDIT_RU.md`](TIV_5_2_Validation/RED_TEAM_AUDIT_RU.md)):**
> In `external_pkgs/src/idm_model.c` the fixed `tiu_tau = 153` enters as τ_I = 153 Gyr with c_I = 1. This puts the
> transition scale at k* ~ 10⁻⁵ h/Mpc, so F(k) ≈ 1 on all observed scales. The run therefore tested a
> **scale-independent** μ = 1 + β², γ = 1 − η. Since `idm_model.c` has no time dependence, that modification acts
> from early times. The run did not test the k-dependent knee of the
> theory. This is also why `tiu_Lc` is unconstrained.
> Two further problems: the cτ → h⁻¹Mpc conversion divides by h instead of multiplying, and the patched hi_CLASS
> sources used for the chains are not in the repository.
> The run must be repeated before it is quoted as a test of TIV (checklist item B4 below).

---

## 🔬 TIV 5.2 — independent validation and red-team audit (Nov 2026)

Folder: [`TIV_5_2_Validation/`](TIV_5_2_Validation/). It contains the full report (Russian), code, results, figures,
the MGCAMB patch and a corrected paper draft. Every number below can be reproduced from the scripts there.

The cosmology sector of TIV 5.2 ([`TIV_v5_2.pdf`](TIV_v5_2.pdf), eq. 8) predicts

    μ(k,a) = 1 + β_I² A(a) F,   γ(k,a) = 1 − η_I A(a) F,   F = k²/(k² + a²/L_I²),   L_I² = ξ_I² + (c_I c τ_I)²,

together with a causal memory with relaxation time τ_I.

### What was done

1. **Red-team audit of an AI-agent validation package** (gates G1–G7). The spectral (ghost/tachyon) analysis, G1, is
   **confirmed**. The physical-model gate G2 reaches the right verdict for the wrong reasons. The Boltzmann, competitor,
   UV–IR and reproducibility claims (G3, G4, G6, G7) **do not hold as stated**. Examples:
   - the knee scale was wrong by a factor of 300;
   - the signal was underestimated by a factor of 45;
   - the "ΛCDM" reference was not ΛCDM;
   - the "k-essence" competitor was an arbitrary fitting function;
   - the UV–IR scan was run with the noise switched off.

   Each defect is reproduced with the agent's own functions.
2. **MGCAMB-TIV.** Eq. (8) was implemented in MGCAMB, a full Boltzmann code for CMB, lensing, P(k) and fσ8, with
   analytic time derivatives and three readings of the unspecified A(a). Validation:
   - GR limit to 10⁻⁶;
   - an independent quasi-static solver agrees to 1–3 % of the effect;
   - CLASS and CAMB agree to 0.2 %.

   An abrupt switch-on of A(a) produced numerical artefacts. These were found and removed with a smooth onset.
3. **First comparison with real data:** Planck 2018 CMB lensing + Planck 2018 high-ℓ TTTEEE + SDSS/eBOSS DR16
   BAO/RSD, as a profile likelihood.
4. **Stage-IV forecast against genuine competitors:** ΛCDM, k-essence (a clustering dark-energy fluid), Yukawa
   scalar–tensor theory, and Horndeski in the α-basis (hi_class).
5. **The memory τ_I** (the paper's main claim to novelty) was solved with the paper's telegraph kernel. An
   **ISW × galaxy** estimator and symbolic theory checks (SymPy) were also built.
6. A **corrected paper draft** (v2, LaTeX, compiled) replaces the numbers that could not be reproduced.

### Main results

| Question | Answer |
|---|---|
| Is the paper's pilot β_I = 0.1 allowed by data? | **Yes.** Δχ² = −1.8 (onset z ≈ 50) and −0.85 (onset z ≈ 9) relative to ΛCDM |
| Upper limits (Δχ² = 4) | β_I ≲ 0.20 (onset z ≈ 50); not reached by 0.2 (onset z ≈ 9); β_I ≲ 1.0 if A ∝ Ω_DE(a). The slip η_I is practically unconstrained |
| Do the data prefer TIV? | **No.** The largest \|Δχ²\| ≈ 2.4 (about 1.5σ) comes from plik-lite (the known Planck PR3 lensing-like anomaly) and one eBOSS QSO fσ8 point. The Planck lensing reconstruction pulls the opposite way |
| Signal size at β_I = 0.1 (late reading) | fσ8 +1.7 %, P(k = 0.3 h/Mpc) +3.2 %, C_L^φφ +3.1 %. With A ∝ Ω_DE every effect is 20–30 times smaller |
| The paper's claimed signatures | Lensing 2–4 %: **reproduced**. fσ8 3–7 %: needs β_I ≈ 0.14–0.2. ISW phase lag 2–5 %: **not reproduced** (S/N of TIV−ΛCDM in ISW × galaxy ≈ 0.04) |
| Distinguishable from ΛCDM / k-essence? (Stage-IV) | Marginal at the pilot value (Δχ² ≈ 5); clear for β_I ≳ 0.15 |
| Distinguishable from Yukawa scalar–tensor theory? | **No** for the static part (Δχ² ≤ 1.2). The static eq. (8) is identical to the Bertschinger–Zukin form (s = −2) |
| Memory τ_I | For τ_I = 0.3–1 Gyr it removes 15–77 % of the MG enhancement at k ≲ 0.1 h/Mpc (ΔP up to −1.5 %). This is robust to the onset epoch and is **the only candidate TIV-specific signature**. It has not yet been tested against a shifted static knee |

**Where the theory stands:** the cosmology sector of TIV 5.2 is an *allowed, not-excluded* phenomenology of the
finite-range-scalar (Yukawa) class. Current data neither exclude it nor prefer it. Its only potentially distinctive
prediction is the memory τ_I. Computation alone cannot prove the theory. What it can do is make the theory sharp
enough to be falsified, and the list below is what remains to get there.

### What must be done before handing the calculations to astronomers and astrophysicists

At present an external specialist could not tell *which* model to test. β_I(a) is undefined, and the predictions
change by a factor of 20–30 with it. The static part is also a model that is already known. The order is A
(blocking), then B and C.

**A. Close the theory (blocking)**
- **A1.** Add an explicit field–matter coupling to action (3), for example a conformal A(I) in the matter metric or a
  dark-matter-only coupling. Derive μ, γ, k*(a), β_I(a) and η_I(a) from it. With the present minimal coupling,
  β_I and η_I do not follow from the action.
- **A2.** Fix the time dependence β_I(a), η_I(a) and the onset epoch. The paper's numbers correspond only to the
  reading "constant β_I, onset at z ≳ 10".
- **A3.** Resolve the dimension conflict of c_I between eq. (4), where it is a diffusion coefficient, and eq. (8),
  where it is a velocity. A knee at 0.3–1 h/Mpc requires c_I ≲ 0.015/τ_I[Gyr].
- **A4.** Solar-system consistency. An unscreened coupling to baryons gives |γ_PPN − 1| = η_I, and Cassini requires
  |η_I| ≲ 2·10⁻⁵. The theory needs a screening mechanism or a dark-matter-only coupling.
- **A5.** Predict a TIV-specific relation: η_I(β_I) different from the scalar–tensor η = 2β²/(1+β²), or a fixed
  τ_I–L_I link. Without one, static TIV is observationally a known theory.
- **A6.** Specify the initial conditions of the memory sector at early times.

**B. Finish the computation**
- **B1.** Put the memory τ_I into MGCAMB as a μ_eff(k,a) table. This is exact by the linear equivalence theorem
  shown in the report. Validate it against the quasi-static solver.
- **B2.** Decisive test: fit static competitors with a free knee (Bertschinger–Zukin with free λ and s; Yukawa
  scalar–tensor) to "TIV with memory" on Stage-IV mocks. Δχ² > 9 would be the first TIV-specific testable
  signature.
- **B3.** Replace the profile likelihood with a full MCMC (Cobaya, all ΛCDM parameters free) on current data:
  Planck PR4 + ACT DR6 lensing + DESI DR2 BAO (+ full-shape/RSD) + SNe Ia (Pantheon+ / DES-Y5 / Union3).
- **B4.** Repeat the Feb 2026 hi_CLASS run with corrected units, the intended τ_I and a smooth A(a). Commit the
  patched sources. Cross-validate hi_CLASS-TIV against MGCAMB-TIV at identical parameters, aiming for agreement
  better than 1 % of the effect.
- **B5.** Model the nonlinear regime. The knee at k* ~ 0.3–1 h/Mpc is quasi-nonlinear, so weak-lensing and
  clustering comparisons need MG N-body or the halo-model reaction approach, not ΛCDM halofit.
- **B6.** Use a consistent background. All runs so far assume a ΛCDM background; derive w_I(a) from the action.
- **B7.** Improve code quality: CI tests (GR limit, QSA comparison), pinned versions, a parameter-mapping document,
  and an external review of the MGCAMB patch by a developer of MG Boltzmann codes.

**C. Prepare the hand-off package**
- **C1.** Freeze 2–4 benchmark models: all parameters, A(a) and onset, derived from the closed theory and not tuned
  to the data.
- **C2.** For each benchmark, produce μ, γ, Σ(k,z) tables, P(k,z)/P_ΛCDM, fσ8(z) and C_ℓ^TT/EE/φφ with numerical
  accuracy. Publish them as a versioned release with a DOI (e.g. Zenodo).
- **C3.** Provide the run files: MGCAMB / hi_CLASS ini files, Cobaya yaml and the exact environment.
- **C4.** Write a 3–5 page technical note: the model, its assumptions, priors, the validated range (linear scales)
  and **explicit falsification criteria**. These are: β_I < 0.05 (late reading) at Stage-IV precision; a measured
  η/β² equal to the scalar–tensor value; no knee at k ~ 1/L_I; no memory-induced suppression at k ≲ 0.1 h/Mpc.
- **C5.** Update the theory paper's numbers. The v2 draft in `TIV_5_2_Validation/paper/` already does this and
  drops the ISW phase-lag claim.

**Who to approach, and when.**
- After A1–A3 and B1–B3: cosmologists who test modified gravity with μ–Σ parameterisations (MG/DE working groups of
  DESI, Euclid, LSST-DESC, ACT/Simons Observatory).
- For B5: specialists in MG N-body simulations.
- Already now: the MGCAMB-TIV patch and its validation can go to an MG-Boltzmann-code developer for review (B7).

Not yet derived, and not blocking for the cosmology tests: the micro-to-macro (UV–IR) bridge from the graph
dynamics of Part I to the sign of α and to τ_I.

---

## 🔒 License

This project is released under the  
**Creative Commons Attribution-NonCommercial-ShareAlike 4.0 International (CC BY-NC-SA 4.0)** license.  
Full terms can be found in the LICENSE file.

This means:

✅ You may copy, redistribute, and adapt the work for non-commercial purposes.  
🔁 Derivative works must carry the same license.  
📎 You must give appropriate credit to the original authors.

---

## 💼 Commercial Use

Commercial use of this model, code, or derivative implementations requires a separate licensing agreement.

- See: `README_Commercial_Use.txt`  
- Contact: [spectator.ibn.al.haytham@gmail.com](mailto:spectator.ibn.al.haytham@gmail.com)

We welcome commercial inquiries and collaboration offers, including licensing, consulting, or applied research using the model (e.g., in AI, complex systems, quantum-inspired algorithms).

---

## 📘 Citation

If you use this work in your academic research, please cite it.

**Plain Text:**

Opolinsky, I., ChatGPT, Gemini (2025). *Emergent Locality from Informational Graph Dynamics: A Constructive Model of Quantum-like Behavior*. arXiv preprint.

**BibTeX:**

```bibtex
@misc{Opolinsky2025Emergent,
  title={{Emergent Locality from Informational Graph Dynamics: A Constructive Model of Quantum-like Behavior}},
  author={Igor Opolinsky and ChatGPT and Gemini},
  year={2025},
  note={arXiv preprint},
  eprint={XXXX.XXXXX},
  archivePrefix={arXiv}
}
```

*Note: Replace `XXXX.XXXXX` with the actual arXiv ID once assigned.*

---

## 🌌 Vision

We believe that this framework can help bridge the gap between information theory, emergent spacetime, and quantum foundations.

If you're interested in contributing, applying this model, or extending it to new domains — reach out!
