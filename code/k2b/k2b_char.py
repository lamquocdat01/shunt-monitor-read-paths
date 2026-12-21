"""k2b_char.py — Đề tài 22, K2b: phân tích CHAR (PREREG_K2B §4). python code/k2b/k2b_char.py <data> <char_k2.json> <out.json>"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2b_lib as B
L = B.L
D, K2, OUT = sys.argv[1:4]
k2 = json.load(open(K2, encoding='utf-8')); kern = k2['step']['kernel']; cfg = k2['step']['config']['raw']
res = {}
r = L.load_run(os.path.join(D, 'kb_step.npz'), os.path.join(D, 'kb_step.json'))
on, off = L.load_edges(os.path.join(D, 'kb_step_edges.csv'))
k_new, fits = L.fit_kernel(r['t'], r['I'], on, off, win=4.0)
dI = float(np.median([np.median(r['I'][(r['t'] > b - 1.5) & (r['t'] < b - .05)]) for b in off]) -
           np.median([np.median(r['I'][(r['t'] > a - 1.5) & (r['t'] < a - .05)]) for a in on]))
res['step'] = dict(check=k_new, fits=fits, dI_A=dI, cfg0=r['meta']['cfg0'], cfg_ok=r['meta']['cfg0'] == cfg,
                   tau_rel=k_new.get('tau', float('nan')) / kern['tau'] - 1)
res['kernel_used'] = kern
rows = []
for f in sorted(glob.glob(os.path.join(D, 'kb_floor_*.npz'))):
    lab = os.path.basename(f)[:-4]
    r, on, off, lg = B.load(D, lab)
    a = B.alpha_run(r, on, off, lg, kern)
    a.update(label=lab, group=r['meta']['extra']['cell'], excluded=B.exclusions(r['meta'], a, on, cfg))
    rows.append(a)
good = [x for x in rows if not x['excluded']]
gs = {}
for x in good: gs.setdefault(x['group'], []).append(x)
gl = [g for g in gs.values() if len(g) >= 3]
res['floor'] = B.floor_nu(gl) if gl else None
res['floor_groups'] = {g: dict(n=len(v), sd=float(np.std([x['alpha'] for x in v], ddof=1)) if len(v) > 1 else None,
                               phase_sd=float(np.std([x['phase'] for x in v])), mean=float(np.mean([x['alpha'] for x in v]))) for g, v in gs.items()}
lg = np.genfromtxt(os.path.join(D, 'logger.csv'), delimiter=',')
d = np.diff(lg[:, 0]); d = d[d < 1.5]
res['T_log'] = float(np.mean(d)); res['T_log_sd'] = float(np.std(d)); res['n_log'] = int(len(lg))
res['read_s'] = float(np.mean(lg[:, 1] - lg[:, 0]))
res['race'] = dict(max_dev_A=max(x['log_raw_maxdev_A'] for x in rows), exact=float(np.mean([x['log_raw_exact'] for x in rows])))
res['gate'] = bool(res['step']['cfg_ok'] and abs(res['step']['tau_rel']) <= 0.05 and k_new['type'] == 'ema' and res['floor'] and
                   res['floor']['dof'] >= 12 and res['T_log_sd'] < 0.002)
res['rows'] = rows
json.dump(res, open(OUT, 'w', encoding='utf-8'), indent=1, default=float)
print(json.dumps({k: v for k, v in res.items() if k != 'rows'}, indent=1, default=float))
print('excluded', [(x['label'], x['excluded']) for x in rows if x['excluded']])
