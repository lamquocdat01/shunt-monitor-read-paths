"""k2_design.py — Đề tài 22, K2: chọn lưới từ số CHAR, dự đoán, khoảng MC, công suất (PREREG_K2_22 §5–§7).
Dùng: python code/k2/k2_design.py <char_json> <out_dir> [L_train_s=60]
Ra: <out_dir>/K2_GRID.csv, power_k2.json, plan_grid.json (kế hoạch job cho Orin).
"""
import csv, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2_lib as L

CH = json.load(open(sys.argv[1], encoding='utf-8'))
OUT = sys.argv[2]
LTR = float(sys.argv[3]) if len(sys.argv) > 3 else 60.0
os.makedirs(OUT, exist_ok=True)
N_RUNS, N_FLOOR = 30, 15
TL = CH['sysfs']['T_log_mean']
TA = CH['cvrf']['T_avg_fit']
kernel = CH['step']['kernel']
dI = CH['step']['dI_A']
FL = {p: CH['floor'][p] for p in ('log', 'cvrf')}
T_path = {'log': TL, 'cvrf': TA}

# ---- cấu hình tải (PREREG §5.1): khoá P = m·T_log, w = 0,5·T_log; D = 0,25 (m = 2) và 0,5 (m = 1)
configs = []
for D, m in ((0.25, 2), (0.5, 1)):
    P = m * TL; w = D * P; n = int(round(LTR / P))
    configs.append(dict(cfg='locked_D%.2f' % D, lock='locked', D=D, P=P, w=w, n=n))
# không khoá: quét P trong [0,8; 1,25]·P_khoá, bước 1 ms, w = D·P, n = round(L/P); ràng buộc K_log ≥ 7;
# chọn P có SD_log (Eq. 2) lớn nhất trong T_log·(1 ± 0,001) là nhỏ nhất (bền với trôi nhịp log)
for D, m in ((0.25, 2), (0.5, 1)):
    Pl = m * TL
    best = None
    for P in np.arange(0.8 * Pl, 1.25 * Pl, 0.001):
        w = D * P; n = int(round(LTR / P))
        K, a = L.beat_K(TL, P, n, kernel)
        if K < 7:
            continue
        sd = max(np.sqrt(L.var_closed(P, w, n, TL * s, kernel)) for s in (0.999, 1.0, 1.001))
        if best is None or sd < best[0]:
            best = (sd, P, w, n, K)
    configs.append(dict(cfg='unlocked_D%.2f' % D, lock='unlocked', D=D, P=float(best[1]), w=float(best[2]), n=int(best[3])))

# ---- dự đoán 8 ô
cells = []
alaw = {}
for c in configs:
    for path in ('log', 'cvrf'):
        T = T_path[path]
        sd_mc, a = L.sd_pred_mc(c['P'], c['w'], c['n'], T, kernel, n_theta=4000, seed=hash((c['cfg'], path)) % 2**31)
        sd_cf = float(np.sqrt(L.var_closed(c['P'], c['w'], c['n'], T, kernel)))
        sfl = L.sigma_floor(FL[path], c['P'], c['w'], c['n'], dI)
        K, a_h = L.beat_K(T, c['P'], c['n'], kernel)
        sdp = float(np.sqrt(np.var(a) + sfl ** 2))
        band, _ = L.band_mc(a, sfl, N_RUNS, B=20000, n_floor=N_FLOOR, seed=7, sd_pred=sdp)
        # Model 1 (cửa sổ độc lập) cho dự đoán thay thế
        rng = np.random.default_rng(3)
        a1 = np.array([L.alpha_sim_indep(c['P'], c['w'], c['n'], T, rng) for _ in range(4000)])
        cell = dict(cell='%s_%s' % (path, c['cfg']), path=path, **c, T=T, K=K, K_harm=a_h, sd_law_mc=sd_mc, sd_law_closed=sd_cf,
                    sigma_floor=sfl, sd_pred=sdp, band_lo=band[0], band_hi=band[1], sd_indep=float(np.std(a1)))
        cells.append(cell)
        alaw[cell['cell']] = (a - a.mean(), a1 - a1.mean())

# ---- công suất
rng = np.random.default_rng(22)
NT = 400


def outcome(sim):
    """sim: dict cell -> 30 alpha. Trả (T1, T2, pass)."""
    sds = {k: np.std(v, ddof=1) for k, v in sim.items()}
    lbs = []
    for D in ('0.25', '0.50'):
        a, b = sim['log_locked_D%s' % D], sim['log_unlocked_D%s' % D]
        bs = [np.std(rng.choice(a, N_RUNS), ddof=1) / np.std(rng.choice(b, N_RUNS), ddof=1) for _ in range(400)]
        lbs.append(np.percentile(bs, 2.5))
    t1 = min(lbs) >= 10
    inb = sum(c['band_lo'] <= sds[c['cell']] / c['sd_pred'] <= c['band_hi'] for c in cells)
    t2 = inb >= 7
    return t1, t2, t1 and t2


def draw(c, hyp):
    sfl = c['sigma_floor'] * np.sqrt((N_FLOOR - 1) / rng.chisquare(N_FLOOR - 1))
    noise = rng.normal(0, sfl, N_RUNS)
    a_law, a_ind = alaw[c['cell']]
    if hyp == 'law' or (hyp == 'H_mean' and c['path'] == 'cvrf'):
        return rng.choice(a_law, N_RUNS) + noise
    if hyp == 'H_indep':
        return rng.choice(a_ind, N_RUNS) + noise
    if hyp == 'H_mean':   # log = trung bình của giây trước (hộp κ = 1)
        th = rng.uniform(0, c['T'], N_RUNS)
        return np.array([L.alpha_sim_mean_second(c['P'], c['w'], c['n'], c['T'], x) for x in th]) + noise


power = {}
for hyp in ('law', 'H_indep', 'H_mean'):
    res = [outcome({c['cell']: draw(c, hyp) for c in cells}) for _ in range(NT if hyp != 'H_mean' else 200)]
    power[hyp] = dict(p_T1=float(np.mean([r[0] for r in res])), p_T2=float(np.mean([r[1] for r in res])),
                      p_pass=float(np.mean([r[2] for r in res])), n_trials=len(res))
ok = power['law']['p_pass'] >= 0.85 and power['H_indep']['p_pass'] <= 0.05 and power['H_mean']['p_pass'] <= 0.05

# ---- kế hoạch job: 4 cấu hình × 30 run, xen kẽ vòng tròn; pha ngẫu nhiên đều so với lưới tick
runs = []
for rep in range(1, N_RUNS + 1):
    for c in configs:
        runs.append(dict(label='k2_%s_r%02d' % (c['cfg'], rep), cfg=c['cfg'], cell=c['cfg'], rep=rep, P=c['P'], w=c['w'],
                         n=c['n'], phase_mode='tick', kind='grid'))
# bù: tối đa 3 run/cấu hình, chạy sau lưới chính chỉ khi run tương ứng bị loại (job phụ, cùng tham số)
plan = dict(tlog=TL, phi0=0.0, seed=2212, gap_s=3.0, runs=runs)
est_h = sum(c['n'] * c['P'] + 9 + 7 + 3 + 4 for c in configs) * N_RUNS / 3600
json.dump(plan, open(os.path.join(OUT, 'plan_grid.json'), 'w'), indent=1)
with open(os.path.join(OUT, 'K2_GRID.csv'), 'w', newline='', encoding='utf-8') as f:
    wr = csv.DictWriter(f, fieldnames=list(cells[0].keys()))
    wr.writeheader(); [wr.writerow(c) for c in cells]
out = dict(L_train=LTR, T_log=TL, T_avg=TA, kernel=kernel, dI_A=dI, configs=configs, cells=cells, power=power,
           power_ok=bool(ok), est_grid_hours=est_h)
json.dump(out, open(os.path.join(OUT, 'power_k2.json'), 'w', encoding='utf-8'), indent=1, default=float)
for c in cells:
    print('%-24s P %.4f w %.4f n %3d K %5.2f sd_law %.5f (cf %.5f) floor %.5f pred %.5f band [%.3f; %.3f] indep %.4f' % (
        c['cell'], c['P'], c['w'], c['n'], c['K'], c['sd_law_mc'], c['sd_law_closed'], c['sigma_floor'], c['sd_pred'],
        c['band_lo'], c['band_hi'], c['sd_indep']))
print(json.dumps(power), 'ok', ok, 'grid h %.2f' % est_h)
