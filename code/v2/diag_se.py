"""Why are the errors too small in N4 and N8?  Practice seed 2000 only."""
import sys, json
from multiprocessing import get_context
import numpy as np, torch
sys.path.insert(0, '.')
from gate import NODES, SCENARIOS, calibrate_limit, geometry, simulate, tensors
from model import BOUNDS, NAMES, fit, quadrature

def one(job):
    name, rep, limit = job
    torch.set_num_threads(1)
    geo = geometry(); rng = np.random.default_rng([2000, list(SCENARIOS).index(name), rep])
    sample, y, det = simulate(geo, rng, limit, **SCENARIOS[name])
    data = tensors(sample, y, det, limit)
    a = fit(data, quadrature(*NODES))
    b = fit(data, quadrature(20, 23, 13), robust=False)
    at_bound = [NAMES[i] for i, (v, (lo, hi)) in enumerate(zip(a['theta'], BOUNDS)) if not lo + 1e-6 < v < hi - 1e-6]
    return {'scenario': name, 's1_used': float(a['theta'][3]), 's1_fine': float(b['theta'][3]), 'se': float(a['se'][3]),
            'width_sd': float(np.exp(a['theta'][10])), 'centre_sd': float(np.exp(a['theta'][7])), 'at_bound': at_bound}

if __name__ == '__main__':
    limit = calibrate_limit(geometry())
    jobs = [(n, r, limit) for n in ('N4', 'N8') for r in range(40)]
    with get_context('spawn').Pool(40) as pool:
        rows = pool.map(one, jobs, chunksize=1)
    json.dump(rows, open('diag_se.json', 'w'))
    for n in ('N4', 'N8'):
        s = [r for r in rows if r['scenario'] == n]
        u = np.array([r['s1_used'] for r in s]); f = np.array([r['s1_fine'] for r in s]); se = np.array([r['se'] for r in s])
        print(n, 'sd of s1: used integration %.4f, fine integration %.4f | median se %.4f' % (u.std(), f.std(), np.median(se)))
        print('    |used - fine| median %.4f, 90th pct %.4f, max %.4f' % (np.median(abs(u-f)), np.quantile(abs(u-f), .9), abs(u-f).max()))
        print('    false alarms: used %.2f | fine estimate with same se %.2f' % (np.mean(abs(u/se) > 1.96), np.mean(abs(f/se) > 1.96)))
        print('    fitted width sd: median %.3f (truth 0.25) | fits with a parameter on a bound:' % np.median([r['width_sd'] for r in s]),
              {k: sum(k in r['at_bound'] for r in s) for k in NAMES if any(k in r['at_bound'] for r in s)})
