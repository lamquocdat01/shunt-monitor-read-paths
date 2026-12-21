"""k2b_analyze.py — Đề tài 22, K2b: phân tích đăng ký (PREREG_K2B §6–§7). Không sửa sau tag prereg-k2b-v1.
python code/k2b/k2b_analyze.py <grid_data> <char_k2.json> <power_k2b.json> <out_dir>  → numbers_k2b.json, k2b_runs.csv"""
import csv, glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2b_lib as B
if hasattr(sys.stdout, 'reconfigure'): sys.stdout.reconfigure(encoding='utf-8')
DD, K2, PW, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
cfg = json.load(open(K2, encoding='utf-8'))['step']['config']['raw']; pw = json.load(open(PW, encoding='utf-8')); kern = pw['kernel']
rows = []
for f in sorted(glob.glob(os.path.join(DD, 'kb_[LUM]*.npz'))):
    lab = os.path.basename(f)[:-4]
    r, on, off, lg = B.load(DD, lab)
    a = B.alpha_run(r, on, off, lg, kern)
    a.update(label=lab, cell=r['meta']['extra']['cell'], rep=r['meta']['extra']['rep'], repl='_x' in lab,
             tj=r['meta']['temps1'].get('tj-thermal'), excluded=B.exclusions(r['meta'], a, on, cfg))
    rows.append(a)
with open(os.path.join(OUT, 'k2b_runs.csv'), 'w', newline='', encoding='utf-8') as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
use, cells = {}, []
for c in pw['cells']:
    rr = [x for x in rows if x['cell'] == c['cell']]
    g = [x for x in sorted(rr, key=lambda x: (x['repl'], x['rep'])) if not x['excluded']][:30]
    use[c['cell']] = g
    al = np.array([x['alpha'] for x in g]); s = float(np.std(al, ddof=1)) if len(g) > 2 else float('nan')
    r, sl = B.corr_slope([x['alpha_sim'] for x in g], al) if len(g) > 2 else (float('nan'),) * 2
    ratio = s / c['sd_pred']; full = len(g) == 30
    cells.append(dict(cell=c['cell'], role=c['role'], P=c['P'], D=c['D'], n=c['n'], K=c['K'], n_valid=len(g), n_excl=sum(bool(x['excluded']) for x in rr),
                      sd_law=c['sd_mc'], sfl=c['sfl'], sd_pred=c['sd_pred'], sd_obs=s, ratio=ratio, band=c['band'], above_floor=c['sd_law'] >= 3 * c['sfl'],
                      in_band=bool(full and c['band'][0] <= ratio <= c['band'][1]), sd_indep=c['sd_indep'], mean=float(al.mean()),
                      mean_sim=float(np.mean([x['alpha_sim'] for x in g])), r=r, slope=sl,
                      sd_resid=float(np.std(al - np.array([x['alpha_sim'] for x in g]), ddof=1))))
by = {c['cell']: c for c in cells}
rng = np.random.default_rng(2); T1 = []
for a, b in pw['pairs']:
    x, y = [z['alpha'] for z in use[a]], [z['alpha'] for z in use[b]]
    T1.append(dict(pair=[a, b], R=by[a]['sd_obs'] / by[b]['sd_obs'], ci=B.r_boot(x, y, 20000, rng), R_pred=by[a]['sd_pred'] / by[b]['sd_pred']))
t1 = all(x['ci'][0] >= 10 for x in T1); nin = sum(c['in_band'] for c in cells); t2 = nin >= pw['need']
t3 = all(by[a]['r'] >= 0.95 and 0.9 <= by[a]['slope'] <= 1.1 for a, _ in pw['pairs'])
out = dict(outcome='ĐẠT' if t1 and t2 and t3 else 'KHÔNG ĐẠT', T1=t1, T2=t2, T3=t3, t1=T1, n_in=nin, need=pw['need'], n_cells=len(cells), cells=cells,
           n_runs=len(rows), n_excl=sum(bool(x['excluded']) for x in rows), excl={x['label']: x['excluded'] for x in rows if x['excluded']},
           T_log_grid=float(np.mean([x['T_run'] for x in rows])), log_raw_exact=float(np.mean([x['log_raw_exact'] for x in rows])),
           log_raw_maxdev_A=max(x['log_raw_maxdev_A'] for x in rows))
json.dump(out, open(os.path.join(OUT, 'numbers_k2b.json'), 'w', encoding='utf-8'), indent=1, ensure_ascii=False, default=float)
print(out['outcome'], 'T1', t1, [(x['pair'], round(x['R'], 1), np.round(x['ci'], 1).tolist()) for x in T1], 'T2', nin, '/', len(cells), t2, 'T3', t3)
for c in cells:
    print('%(cell)s n=%(n_valid)d excl %(n_excl)d obs %(sd_obs).4f pred %(sd_pred).4f ratio %(ratio).3f in=%(in_band)s r %(r).3f slope %(slope).3f mean %(mean).4f/%(mean_sim).4f resid %(sd_resid).4f' % c, np.round(c['band'], 3))
print('excluded', out['excl'])
