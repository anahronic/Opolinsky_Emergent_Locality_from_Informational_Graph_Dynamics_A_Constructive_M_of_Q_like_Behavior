"""Action (3) has no I-matter coupling: the scalar affects growth only through its own
density perturbation (clustering DE). Isolate that effect with CAMB fluid DE at FIXED background:
ratio P(cs2 small)/P(cs2=1) for w=-1+eps. Compare shape/size with TIV eq.(8) (mu-1 -> beta^2 at k>>k*)."""
import json, numpy as np, camb
out = {}
for w in (-0.99, -0.95, -0.9):
    Ps = {}
    for cs2 in (1.0, 1e-4, 1e-6):
        p = camb.set_params(H0=67.36, ombh2=0.02237, omch2=0.12, As=2.1e-9, ns=0.9649, tau=0.0544)
        p.set_dark_energy(w=w, cs2=cs2, dark_energy_model='fluid')
        p.set_matter_power(redshifts=[0.0], kmax=2.0)
        r = camb.get_results(p)
        kh, z, P = r.get_matter_power_spectrum(minkh=1e-3, maxkh=1.0, npoints=60)
        Ps[cs2] = P[0]
    for cs2 in (1e-4, 1e-6):
        ratio = Ps[cs2]/Ps[1.0]
        out[f'w={w},cs2={cs2}'] = dict(k=kh.tolist(), ratio=ratio.tolist())
        sel = [0, 20, 40, 59]
        print(f'w={w:+.2f} cs2={cs2:.0e}: P_clust/P_smooth at k=' +
              ', '.join(f'{kh[i]:.3f}:{ratio[i]:.5f}' for i in sel))
json.dump(out, open('results_minimal_coupling.json', 'w'), indent=1)
