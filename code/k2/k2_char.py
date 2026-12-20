"""k2_char.py — Đề tài 22, K2: phân tích CHAR (PREREG_K2_22 §4). Chạy trên PC.
Dùng: python code/k2/k2_char.py <data_dir> <out_json>
Đầu vào (từ job CHAR trên Orin): char_idle.npz/json, char_step.npz/json/_edges.csv, sysfs_check.npz/json,
char_floor_XX.npz/json/_edges.csv (15 run).
"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2_lib as L

D = sys.argv[1]; OUT = sys.argv[2]
res = {}


def ld(name):
    return L.load_run(os.path.join(D, name + '.npz'), os.path.join(D, name + '.json'))


# 1. nhịp CVRF, nhiễu nền khi nghỉ
r = ld('char_idle')
tc = r['t'][r['cvrf']]
dt = np.diff(tc)
k = np.round((tc - tc[0]) / np.median(dt))
T_avg, c0 = np.polyfit(k, tc, 1)
res['cvrf'] = dict(n=int(len(tc)), dt_median=float(np.median(dt)), dt_p05=float(np.percentile(dt, 5)),
                   dt_p95=float(np.percentile(dt, 95)), T_avg_fit=float(T_avg),
                   resid_rms=float(np.std(tc - (c0 + T_avg * k))))
res['idle'] = dict(I_median_A=float(np.median(r['I'])), I_sd_A=float(np.std(r['I'])), poll_hz=r['meta'].get('poll_hz'),
                   n_levels=int(len(np.unique(r['I']))), maint=r['meta'].get('journal_maint'),
                   ssh=[r['meta'].get('ssh0'), r['meta'].get('mid', {}).get('ssh'), r['meta'].get('ssh1')])
# allan-like: SD of 1 s means
tt, II = r['t'], r['I']
bins = np.floor((tt - tt[0]) / 1.0).astype(int)
m1 = np.array([II[bins == b].mean() for b in range(bins.max())])
res['idle']['sd_1s_means_A'] = float(np.std(m1))

# 2. bậc tải: cửa sổ (EMA hay hộp), trễ, ΔI, hệ số lược từ thanh ghi cấu hình
r = ld('char_step')
on, off = L.load_edges(os.path.join(D, 'char_step_edges.csv'))
kernel, fits = L.fit_kernel(r['t'], r['I'], on, off, win=4.0)
lv_on, lv_off = [], []
for a, b in zip(on, off):
    lv_on.append(np.median(r['I'][(r['t'] > b - 1.5) & (r['t'] < b - 0.05)]))
    lv_off.append(np.median(r['I'][(r['t'] > a - 1.5) & (r['t'] < a - 0.05)]))
cfg = r['meta'].get('cfg0')
avg_code = (cfg >> 9) & 7; vbus_ct = (cfg >> 6) & 7; vsh_ct = (cfg >> 3) & 7; mode = cfg & 7
n_ch = sum((cfg >> s) & 1 for s in (14, 13, 12))
res['step'] = dict(kernel=kernel, fits=fits, dI_A=float(np.median(lv_on) - np.median(lv_off)), I_on_A=[float(x) for x in lv_on],
                   I_off_A=[float(x) for x in lv_off], on_jitter_s=float(np.std(on - np.round(on - on[0]) - on[0])) if len(on) > 1 else None,
                   config=dict(raw=cfg, hex=hex(cfg), avg_code=int(avg_code), vbus_ct_code=int(vbus_ct), vsh_ct_code=int(vsh_ct),
                               mode=int(mode), n_channels=int(n_ch), kappa_comb=float(1.0 / (2 * n_ch)) if mode == 7 else None))

# 3. đối chiếu log sysfs thật (một lần, ≤ 5 phút)
d = np.load(os.path.join(D, 'sysfs_check.npz'))
t = d['t']; I = d['shunt'] * L.I_LSB_A; lg = d['log']
ta, tb, v = lg[:, 0], lg[:, 1], lg[:, 2] / 1000.0
best = None
for lag in np.arange(-0.010, 0.0101, 0.0005):
    raw = L.value_at(t, I, ta + lag)
    ok = ~np.isnan(raw)
    mae = float(np.mean(np.abs(raw[ok] - v[ok])))
    if best is None or mae < best[1]:
        best = (float(lag), mae, float(np.mean(np.abs(raw[ok] - v[ok]) < 1e-9)))
raw0 = L.value_at(t, I, tb)
per = np.diff(ta)
res['sysfs'] = dict(n_log=int(len(ta)), T_log_mean=float(np.mean(per)), T_log_median=float(np.median(per)),
                    T_log_sd=float(np.std(per)), T_log_fit=float(np.polyfit(np.arange(len(ta)), ta, 1)[0]),
                    read_time_mean_s=float(np.mean(tb - ta)), best_lag_s=best[0], mae_at_best_A=best[1],
                    frac_exact_at_best=best[2], mae_at_read_end_A=float(np.nanmean(np.abs(raw0 - v))),
                    max_abs_dev_A=float(np.nanmax(np.abs(L.value_at(t, I, ta + best[0]) - v))))

# 4. sàn σ_floor: 15 run CHAR có tải xung (P = 1,37 s, w = 0,55 s, n = 44, pha đều so với lưới tick);
#    phần dư α_obs − α_luật tại đúng thời điểm lấy mẫu; nhân = kết quả bước 2; T_log, T_avg = bước 3, 1
sem = dict(T_log=res['sysfs']['T_log_mean'], phi0=0.0, lag=0.0, T_avg=res['cvrf']['T_avg_fit'])
rows = []
for f in sorted(glob.glob(os.path.join(D, 'char_floor_*.npz'))):
    name = os.path.basename(f)[:-4]
    r = ld(name)
    on, off = L.load_edges(os.path.join(D, name + '_edges.csv'))
    a = L.run_alphas(r, on, off, sem, kernel=kernel)
    a.update(label=name, ssh=[r['meta'].get('ssh0'), r['meta'].get('mid', {}).get('ssh'), r['meta'].get('ssh1')],
             maint=r['meta'].get('journal_maint'))
    m_ = r['meta']
    ex = []
    if any((x is None) or x != 0 for x in a['ssh']): ex.append('ssh')
    if m_.get('journal_maint') or m_.get('maint0') or m_.get('maint1'): ex.append('maint')
    if max(m_.get('temps1', {}).get('tj-thermal', 0), m_.get('mid', {}).get('temps', {}).get('tj-thermal', 0)) > 85: ex.append('temp')
    if m_.get('cfg0') != res['step']['config']['raw'] or m_.get('cfg1') != res['step']['config']['raw']: ex.append('config')
    if m_.get('rc') != 0 or len(on) != m_.get('n'): ex.append('load')
    if a['max_gap_s'] > 0.1 or a['max_cvrf_gap_s'] > 1.5 * sem['T_avg']: ex.append('gap')
    a['excluded'] = ';'.join(ex)
    rows.append(a)
res['floor_rows'] = rows
good = [x for x in rows if not x['excluded']]
res['floor'] = {p: L.floor_from_runs(good, p) for p in ('log', 'cvrf')} if len(good) >= 12 else None
res['floor_n_good'] = len(good)
json.dump(res, open(OUT, 'w', encoding='utf-8'), indent=1, ensure_ascii=False, default=float)
print(json.dumps({k: v for k, v in res.items() if k != 'floor_rows'}, indent=1, default=float)[:4000])
