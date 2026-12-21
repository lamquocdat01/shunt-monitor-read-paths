"""k2b_design.py — Đề tài 22, K2b: chọn 10 ô, dự đoán, khoảng, công suất, kế hoạch (PREREG_K2B §5–§6).
python code/k2b/k2b_design.py <char_k2b.json> <out_dir> [L_train_s=48]"""
import csv, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2b_lib as B
L = B.L
CH = json.load(open(sys.argv[1], encoding='utf-8')); OUT = sys.argv[2]; LTR = float(sys.argv[3]) if len(sys.argv) > 3 else 48.0
os.makedirs(OUT, exist_ok=True)
NR = 30; T = CH['T_log']; kern = CH['kernel_used']; dI = CH['step']['dI_A']; fl = CH['floor']; dof = fl['dof']


def sd(P, w, n, T_=None, k=None): return float(np.sqrt(L.var_closed(P, w, n, T_ or T, k or kern, qmax=60)))


def info(P, D, need_ok=False):
    w = D * P; n = int(round(LTR / P)); s = sd(P, w, n)
    if need_ok and s < 0.010: return None
    K, a = L.beat_K(T, P, n, kern)
    sens = max(abs(x / s - 1) for x in (sd(P, w, n, T * 1.0003), sd(P, w, n, T * 0.9997), sd(P, w + 0.02, n),
                                        sd(P, w, n, k=dict(kern, tau=kern['tau'] * 1.05))))
    return dict(P=float(P), D=D, w=float(w), n=n, sd_law=s, K=K, K_harm=a, sens=sens,
                env=float(np.sqrt(B.v_env(P, w, n, T, kern)) / s), sfl=B.sigma_floor(fl, P, w, n, dI))


def ok(c):   # trên sàn; vùng K3 cho r ≥ 0,97 từng pha; tránh K nguyên; tránh khoá bị che; bền với T, w, τ
    return c['sd_law'] >= max(3 * c['sfl'], 0.010) and abs(c['K'] - round(c['K'])) >= 0.2 and c['env'] <= 1.5 and c['sens'] <= 0.15


cfgs = []
for nm, P, D in (('L1', 1.0, 0.25), ('L2', 1.0, 0.50), ('L3', 2.0, 0.35)):
    c = info(P, D); c.update(cell=nm, role='locked'); cfgs.append(c)
PG = np.round(np.arange(0.70, 2.60, 0.001), 3)
for nm, D in (('U1', 0.25), ('U2', 0.50), ('U3', 0.35)):      # không khoá, cùng w/P: SD nhỏ nhất qua luật ok, K ≥ 2
    cand = [c for c in (info(P, D, True) for P in PG) if c and ok(c) and c['K'] >= 2]
    c = min(cand, key=lambda c: c['sd_law']); c.update(cell=nm, role='unlocked'); cfgs.append(c)
for nm, D, tgt, lo, hi in (('M1', 0.30, 0.02, 1.30, 1.70), ('M2', 0.20, 0.04, 0.70, 1.00), ('M3', 0.60, 0.07, 1.02, 1.30),
                           ('M4', 0.15, 0.10, 1.70, 2.60)):   # vùng giữa: K trong [0,25; 1,8], SD gần đích nhất, dải P khác nhau
    cand = [c for c in (info(P, D, True) for P in PG if lo <= P <= hi) if c and ok(c) and 0.25 <= c['K'] <= 1.8]
    c = min(cand, key=lambda c: abs(np.log(c['sd_law'] / tgt)) + c['sens']); c.update(cell=nm, role='mid'); cfgs.append(c)



def alphas(c, k, m=1000):   # pha đều, phân tầng (m điểm giữa khoảng)
    return np.array([L.alpha_sim(c['P'], c['w'], c['n'], T, k, x) for x in (np.arange(m) + 0.5) / m * T])


for i, c in enumerate(cfgs):
    a = alphas(c, kern); s = float(np.std(a))
    c['_a'] = a - a.mean(); c['sd_mc'] = s; c['sd_pred'] = float(np.hypot(s, c['sfl']))
    c['band'] = L.band_mc(a, c['sfl'], NR, B=20000, n_floor=dof + 1, seed=7, sd_pred=c['sd_pred'])[0]
    rng = np.random.default_rng(3)
    c['_i'] = np.array([L.alpha_sim_indep(c['P'], c['w'], c['n'], T, rng) for _ in range(2000)]); c['sd_indep'] = float(np.std(c['_i']))
    box = {'type': 'box', 'L': T, 'delay': 0.0}
    c['_m'] = alphas(c, box)
NEED = int(np.ceil(0.9 * len(cfgs)))
PAIRS = (('L1', 'U1'), ('L2', 'U2'), ('L3', 'U3'))
rng = np.random.default_rng(22)


def trial(h, disc=0.0):
    al, sim = {}, {}
    for c in cfgs:
        sf = c['sfl'] * np.sqrt(dof / rng.chisquare(dof)); base = {'law': c['_a'], 'indep': c['_i'], 'mean': c['_m'], 'floor': np.zeros(1)}[h]
        x = rng.choice(base, NR); extra = 0.02 * (c['role'] == 'locked')     # phần dư 2 % ở ô khoá như K2
        al[c['cell']] = x * (1 + rng.normal(0, disc)) + rng.normal(0, np.hypot(sf, extra if h != 'floor' else 0), NR)
        sim[c['cell']] = x if h == 'law' else rng.choice(c['_a'], NR)
    t2 = sum(c['band'][0] <= np.std(al[c['cell']], ddof=1) / c['sd_pred'] <= c['band'][1] for c in cfgs) >= NEED
    t1 = all(B.r_boot(al[a], al[b], 400, rng)[0] >= 10 for a, b in PAIRS)
    t3 = True
    for a, _ in PAIRS:
        r, s = B.corr_slope(sim[a], al[a]); t3 &= (r >= 0.95 and 0.9 <= s <= 1.1)
    return t1, t2, t3, t1 and t2 and t3


pw = {}
for h, disc, m in (('law', 0, 1000), ('indep', 0, 200), ('mean', 0, 200), ('floor', 0, 200), ('law', 0.05, 400)):
    x = np.array([trial(h, disc) for _ in range(m)]).mean(0)
    pw[h + ('_disc5pct' if disc else '')] = dict(p_T1=x[0], p_T2=x[1], p_T3=x[2], p_pass=x[3], n=m)
est = sum(c['n'] * c['P'] + 19 for c in cfgs) * NR / 3600
okp = pw['law']['p_pass'] >= .85 and all(pw[h]['p_pass'] <= .05 for h in ('indep', 'mean', 'floor')) and all(c['sd_law'] >= 3 * c['sfl'] for c in cfgs) and est <= 6.5
for c in cfgs:
    for k in ('_a', '_i', '_m'): c.pop(k)
runs = [dict(label='kb_%s_r%02d' % (c['cell'], i), cell=c['cell'], rep=i, P=c['P'], w=c['w'], n=c['n'], phase_mode='uniform', kind='grid')
        for i in range(1, NR + 1) for c in cfgs]
json.dump(dict(tlog=T, seed=2221, gap_s=2.0, start_delay_s=40, deadline_h=7.5, runs=runs), open(os.path.join(OUT, 'plan_grid.json'), 'w'), indent=0)
json.dump(dict(L_train=LTR, T_log=T, kernel=kern, dI_A=dI, floor=fl, need=NEED, pairs=PAIRS, cells=cfgs, power=pw, power_ok=bool(okp), est_h=est),
          open(os.path.join(OUT, 'power_k2b.json'), 'w', encoding='utf-8'), indent=1, default=float)
with open(os.path.join(OUT, 'K2B_GRID.csv'), 'w', newline='', encoding='utf-8') as f:
    wr = csv.DictWriter(f, fieldnames=list(cfgs[0])); wr.writeheader(); wr.writerows(cfgs)
for c in cfgs:
    print('%(cell)s %(role)-8s P %(P).3f D %(D).2f n %(n)2d K %(K)6.3f (a=%(K_harm)s) law %(sd_law).4f mc %(sd_mc).4f floor %(sfl).4f env %(env).2f sens %(sens).3f indep %(sd_indep).3f' % c, np.round(c['band'], 3))
print(json.dumps(pw, indent=0), 'power_ok', okp, 'est_h %.2f' % est, 'need', NEED)
