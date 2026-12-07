"""P3 Việc 1 (HN): (mean alpha x w) ở ba ô kappa ~ 1 của K1, so với a*tau (CHAR, P2C). Không sửa dữ liệu."""
import csv, json, sys
import numpy as np
ROOT = sys.argv[1] if len(sys.argv) > 1 else '.'
runs = list(csv.DictReader(open(f'{ROOT}/P2/k1/grid/runs.csv', encoding='utf-8')))
grid = {r['point_id']: r for r in csv.DictReader(open(f'{ROOT}/P2/K1_GRID.csv', encoding='utf-8'))}
fp = json.load(open(f'{ROOT}/P2/e1b/floor_params.json', encoding='utf-8'))
atau_char = fp['a'] * fp['tau_us']
atau_p2c = 360.0
lo, hi = 0.7 * atau_char, 1.3 * atau_char
rng = np.random.default_rng(22)
out = dict(label='HN — lệch trung bình ở kappa ~ 1 (P3 Việc 1); hậu nghiệm', atau_char_us=atau_char,
           atau_p2c_us=atau_p2c, band_us=[lo, hi], B=10000, seed=22, cells={})
for pid in sorted(grid):
    al = np.array([float(r['alpha_I_m3']) for r in runs if r['point_id'] == pid and not r['error']])
    w_us = float(grid[pid]['w_ms']) * 1000
    bs = rng.choice(al, (10000, al.size)).mean(1) * w_us
    c = dict(cfg=grid[pid]['cfg'], w_us=w_us, n=int(al.size), mean_alpha=float(al.mean()),
             se_alpha=float(al.std(ddof=1) / np.sqrt(al.size)), prod_us=float(al.mean() * w_us),
             ci95_us=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])
    c['pred_alpha_char'] = atau_char * (1 - np.exp(-w_us / fp['tau_us'])) / w_us
    c['ratio_to_char'] = c['prod_us'] / atau_char
    c['in_band'] = bool(lo <= c['prod_us'] <= hi)
    out['cells'][pid] = c
k1 = [p for p in out['cells'] if '387F' in p]
out['kappa1_cells'] = k1
out['match'] = all(out['cells'][p]['in_band'] for p in k1)
out['verdict'] = 'khớp' if out['match'] else 'không khớp — chưa giải thích'
json.dump(out, open(f'{ROOT}/P3/hn_bias_kappa1.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
for p, c in out['cells'].items():
    print(p, c['n'], round(c['mean_alpha'], 5), round(c['se_alpha'], 5), round(c['prod_us'], 1), [round(x, 1) for x in c['ci95_us']], round(c['ratio_to_char'], 2), c['in_band'])
print(out['verdict'], lo, hi)
