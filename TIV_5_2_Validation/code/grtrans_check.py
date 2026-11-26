"""Robustness of the n=0 real-data constraint to the MG switch-on epoch (GRtrans)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import real_data_tiv as R
from cobaya.model import get_model
rows = []
for gt in (0.0002, 0.001, 0.01, 0.05):
    for b2 in (0.0, 0.0049, 0.01):
        info = R.info_for(b2, 0.0, 2.0, 0.0)
        if b2 > 0:
            info['theory']['camb']['extra_args']['GRtrans'] = gt
        m = get_model(info)
        c = R.chi2_breakdown(m, {}); c['total'] = sum(c.values())
        rows.append(dict(GRtrans=gt, beta2=b2, chi2=c))
        print(f'GRtrans={gt} beta2={b2}: ' + ', '.join(f'{k.split(".")[-1][:12]}={v:.2f}' for k, v in c.items()), flush=True)
json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results_grtrans_check.json'), 'w'), indent=1)
