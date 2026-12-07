"""K2 dry run, OFFLINE (no SSH). (1) read-path helpers on old Orin traces (results_22/t02_orin); (2) emulated grid:
predictions, Monte Carlo bands and power for T1/T2 under the law and under the independent-window model.
Writes P3/k2_dryrun.json. Parameters are PLACEHOLDERS until CHAR; nothing here is hashed."""
import csv, json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import k2_lib as L
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else '.').resolve()
out = dict(label='K2 dry run, offline, DRAFT (not hashed)', date=time.strftime('%Y-%m-%d %H:%M'))

# (1) read path on existing traces
for name in ('trace_shunt_ch1.csv', 'trace_step.csv'):
    rows = list(csv.reader(open(ROOT / 'results_22/t02_orin' / name, encoding='utf-8')))[1:]
    t = np.array([float(r[0]) for r in rows]); raw = np.array([int(r[1]) for r in rows])
    tu, vu = L.update_instants(t, raw)
    rec = dict(n_samples=len(t), poll_hz=float(len(t) / (t[-1] - t[0])), n_updates=int(len(tu)))
    if len(tu) > 5:
        rec['period'] = L.period_fit(tu, 0.419)
    out['trace_' + name] = rec

# (2) emulated grid: semantics placeholders (CHAR will replace them)
sem = dict(T_avg=0.41906, t_slot_cycle=0.41906 / 64, t_conv=0.41906 / 64 / 6, T_log=1.0010, lag=0.0, log_phase=0.0)
out['semantics_placeholder'] = sem
TL = sem['T_log']
cells = []
TRAIN = 120.0   # s; K1-like geometry scaled to the log tick: locked w = 0.7 T_log, P = 4 T_log; unlocked w = 0.3 T_log, P = 7.85 T_log
for lock in ('locked', 'unlocked'):
    for wf in (0.7, 0.3):
        if lock == 'locked':
            P = 4 * TL
        else:
            P = 7.85 * TL
        D = wf * TL / P
        n = int(round(TRAIN / P)); w = wf * TL
        sc, sl, ml = L.sd_pred_numeric(P, w, n, sem, n_theta=200, seed=7)
        cells.append(dict(cell=f'{lock}_w{wf}', D=D, P=P, w=w, n=n, K_log=L.beat_K(TL, P, n * P / TL), sd_cont=sc, sd_log=sl,
                          mean_log=ml, sd_indep=L.sd_indep(P, w, n, sem)))
out['cells'] = cells
# power (30 runs/cell), noise floor 0.001 added in quadrature, bands from chi-square-like MC of the SD ratio
rng = np.random.default_rng(22); R = 30; B = 2000; noise = 0.001
def band(sd):
    s = np.array([np.std(rng.normal(0, sd, R), ddof=1) for _ in range(B)]) / sd
    return np.percentile(s, [2.5, 97.5])
def trial(gen):
    sds = {c['cell']: np.std(gen(c), ddof=1) for c in cells}
    lk = [c for c in cells if c['cell'].startswith('locked')]; un = [c for c in cells if c['cell'].startswith('unlocked')]
    t1 = min(sds[a['cell']] for a in lk) / max(sds[b['cell']] for b in un) > 10
    fails = 0
    for c in cells:
        pred = np.hypot(c['sd_log'], noise)
        if pred < 0.0025:
            continue
        lo, hi = c['band']
        r = sds[c['cell']] / pred
        fails += not (lo <= r <= hi)
    return t1, fails <= 1
for c in cells:
    c['band'] = band(np.hypot(c['sd_log'], noise)).tolist()
for H, gen in (('law', lambda c: rng.normal(0, np.hypot(c['sd_log'], noise), R)),
               ('H_indep', lambda c: rng.normal(0, np.hypot(c['sd_indep'], noise), R))):
    res = [trial(gen) for _ in range(400)]
    out.setdefault('power', {})[H] = dict(p_T1=float(np.mean([a for a, _ in res])), p_T2=float(np.mean([b for _, b in res])),
                                          p_pass=float(np.mean([a and b for a, b in res])))
json.dump(out, open(ROOT / 'P3/k2_dryrun.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1, default=float)
print(json.dumps({k: v for k, v in out.items() if k != 'cells'}, indent=1, default=float)[:2500])
for c in cells:
    print(c['cell'], 'n', c['n'], 'K_log %.2f' % c['K_log'], 'sd_cont %.5f sd_log %.4f sd_indep %.4f' % (c['sd_cont'], c['sd_log'], c['sd_indep']))
