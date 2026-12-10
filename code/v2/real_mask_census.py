"""Formats of the intensity cells, digits masked in memory.  No value is printed or saved."""
import csv, hashlib, importlib.util, io, re, sys, urllib.request
from collections import Counter, defaultdict
from datetime import timedelta
import numpy as np
INV = '/home/dmlab/Abinash/parker_multisc_inventory'
spec = importlib.util.spec_from_file_location('inventory_fetch', INV + '/scripts/fetch.py')
helpers = importlib.util.module_from_spec(spec); saved_argv, sys.argv = sys.argv, ['x', INV]; spec.loader.exec_module(helpers); sys.argv = saved_argv
raw = urllib.request.urlopen(urllib.request.Request('https://dataverse.harvard.edu/api/access/datafile/10809341', headers={'User-Agent': 'research-check'}), timeout=300).read()
print('sha256 matches the earlier download:', hashlib.sha256(raw).hexdigest() == '476afd99ba678bb5556d991a5f2507dbe2c1295fc2a8f072bbe15f702c1e6b6d')
table = list(csv.reader(io.StringIO(raw.decode('utf-8', 'replace')), delimiter='\t'))
print('header:', table[0][:8])
kept = []
for cells in table[1:]:
    start = helpers.parse_catalog_time(cells[0])
    if start is None:
        onset = helpers.parse_catalog_time(cells[1])
        if onset is None: continue
        start = onset - timedelta(hours=2)
    if helpers.LOW <= start < helpers.HIGH: kept.append(cells)
saved = list(csv.DictReader(open(INV + '/data/richardson_2009_2023.csv')))
print('rows in range', len(kept), '| saved rows', len(saved))
z = np.load('/home/dmlab/Abinash/parker_gate_transformer/rows.npz')
in_sample = {(e, o): int(y) for e, o, y, k in zip(z['event'], z['observer'], z['y'], z['eruption'][:, 3]) if k == 0}
column = {'STB': 3, 'L1': 5, 'STA': 7}
mask = lambda cell: re.sub(r'\d+', '#', cell.strip())
patterns, mismatch = defaultdict(Counter), 0
for i, cells in enumerate(kept):
    for o, c in column.items():
        flag = helpers.detection(cells[c])
        mismatch += flag != saved[i][f'{o}_detected']
        group = {1: 'analysis sample: detected', 0: 'analysis sample: not detected'}.get(in_sample.get((f'R{i:04d}', o)), f'not in sample ({flag})')
        patterns[group][mask(cells[c])] += 1
print('flags that differ from the saved flags:', mismatch)
for g in sorted(patterns): print(f'{g}: {dict(patterns[g].most_common())}')
del raw, table, kept
