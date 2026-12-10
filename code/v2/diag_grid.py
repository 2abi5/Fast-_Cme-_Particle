"""How fine must the integration be?  Worst practice cases from diag_se (seed 2000)."""
import sys, json, time
from multiprocessing import get_context
import numpy as np, torch
sys.path.insert(0, '.')
from gate import SCENARIOS, calibrate_limit, geometry, simulate, tensors
from model import event_log_likelihood, fit, quadrature

def trapezoid(n_u, n_c, n_w, span=4.5):
    """Equally spaced nodes weighted by the normal density."""
    axes = []
    for n in (n_u, n_c, n_w):
        x = np.linspace(-span, span, n); w = np.exp(-0.5 * x ** 2); axes.append((x, w / w.sum()))
    g = np.meshgrid(*[a[0] for a in axes], indexing='ij'); ww = np.meshgrid(*[a[1] for a in axes], indexing='ij')
    return tuple(torch.tensor(v.ravel()) for v in g) + (torch.tensor(np.log((ww[0]*ww[1]*ww[2]).ravel())),)

GRIDS = {'ref GH 32x41x21': ('gh', (32,41,21)), 'GH 12x15x7 (used)': ('gh', (12,15,7)), 'GH 20x23x13': ('gh', (20,23,13)),
         'even 15x41x9': ('tr', (15,41,9)), 'even 17x51x11': ('tr', (17,51,11)), 'even 21x61x11': ('tr', (21,61,11))}

def one(job):
    name, rep, limit = job
    torch.set_num_threads(5)
    geo = geometry(); rng = np.random.default_rng([2000, list(SCENARIOS).index(name), rep])
    sample, y, det = simulate(geo, rng, limit, **SCENARIOS[name]); data = tensors(sample, y, det, limit)
    out = {'case': f'{name}-{rep}'}
    for label, (kind, n) in GRIDS.items():
        grid = quadrature(*n) if kind == 'gh' else trapezoid(*n)
        start = time.time(); r = fit(data, grid, robust=False)
        out[label] = (float(r['theta'][3]), time.time() - start, grid[0].numel())
    return out

if __name__ == '__main__':
    rows = json.load(open('diag_se.json'))
    worst = []
    for n in ('N4', 'N8'):
        sub = [(abs(r['s1_used'] - r['s1_fine']), i) for i, r in enumerate([x for x in rows if x['scenario'] == n])]
        worst += [(n, i) for _, i in sorted(sub, reverse=True)[:6]]
    limit = calibrate_limit(geometry())
    with get_context('spawn').Pool(12) as pool:
        res = pool.map(one, [(n, i, limit) for n, i in worst], chunksize=1)
    json.dump(res, open('diag_grid.json', 'w'))
    ref = np.array([r['ref GH 32x41x21'][0] for r in res])
    for label in GRIDS:
        v = np.array([r[label][0] for r in res])
        print(f'{label:20s} nodes {res[0][label][2]:6d} | s1 error vs reference: median {np.median(abs(v-ref)):.4f} max {abs(v-ref).max():.4f} | seconds per fit {np.median([r[label][1] for r in res]):.0f}')
