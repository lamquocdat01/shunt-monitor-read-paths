"""k2_analyze.py — Đề tài 22, K2: phân tích đã đăng ký (PREREG_K2_22 §6, §8). Không sửa logic sau tag prereg-k2-v1.
Dùng: python code/k2/k2_analyze.py <grid_data_dir> <char_json> <power_json> <out_dir>
Ra: <out_dir>/k2_runs.csv, numbers_k2.json, fig_k2_sdK.png
"""
import csv, glob, json, os, sys
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2_lib as L

DD, CHJ, PWJ, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
CH = json.load(open(CHJ, encoding='utf-8')); PW = json.load(open(PWJ, encoding='utf-8'))
sem = dict(T_log=PW['T_log'], phi0=0.0, lag=0.0, T_avg=PW['T_avg'])
# lag: PREREG §3.3 — log đọc giá trị tức thời tại tick; lag đo ở CHAR chỉ để báo cáo (không dùng trong ước lượng)
TA = PW['T_avg']; CFG = CH['step']['config']['raw']
N_RUNS, REPL_MAX, TEMP_MAX = 30, 3, 85.0

rows = []
for f in sorted(glob.glob(os.path.join(DD, 'k2_*.json'))):
    lab = os.path.basename(f)[:-5]
    if lab.endswith('.state') or not os.path.exists(os.path.join(DD, lab + '.npz')):
        continue
    meta = json.load(open(f))
    r = L.load_run(os.path.join(DD, lab + '.npz'), f)
    on, off = L.load_edges(os.path.join(DD, lab + '_edges.csv'))
    cfgname = meta['extra'].get('cell') or lab.split('_r')[0][3:]
    rep = meta['extra'].get('rep')
    reasons = []
    ssh = [meta.get('ssh0'), meta.get('mid', {}).get('ssh'), meta.get('ssh1')]
    if any((s is None) or (s != 0) for s in ssh):
        reasons.append('ssh')
    if meta.get('journal_maint') or meta.get('maint0') or meta.get('maint1'):
        reasons.append('maint')
    tj = [meta.get('temps1', {}).get('tj-thermal', 0), meta.get('mid', {}).get('temps', {}).get('tj-thermal', 0)]
    if max(tj) > TEMP_MAX:
        reasons.append('temp')
    if meta.get('cfg0') != CFG or meta.get('cfg1') != CFG:
        reasons.append('config')
    if meta.get('rc') != 0 or len(on) != meta['n']:
        reasons.append('load')
    a = L.run_alphas(r, on, off, sem, kernel=PW['kernel'])
    if a['max_gap_s'] > 0.1 or a['max_cvrf_gap_s'] > 1.5 * TA:
        reasons.append('gap')
    rows.append(dict(label=lab, cfg=cfgname, rep=rep, replacement=('_x' in lab), excluded=';'.join(reasons),
                     tj_max=max(tj), **a))
with open(os.path.join(OUT, 'k2_runs.csv'), 'w', newline='', encoding='utf-8') as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); [wr.writerow(x) for x in rows]

# chọn run: run chính hợp lệ theo thứ tự rep, rồi bù (≤ 3/cấu hình); đủ 30 mới thành ô đủ
use, info = {}, {}
for c in PW['configs']:
    main = sorted([x for x in rows if x['cfg'] == c['cfg'] and not x['replacement']], key=lambda x: x['rep'])
    rep_ = sorted([x for x in rows if x['cfg'] == c['cfg'] and x['replacement']], key=lambda x: x['label'])
    ok = [x for x in main if not x['excluded']]
    n_ex = len(main) - len(ok)
    ok += [x for x in rep_ if not x['excluded']][:REPL_MAX]
    use[c['cfg']] = ok[:N_RUNS]
    info[c['cfg']] = dict(n_main=len(main), n_excluded=n_ex, n_repl_used=max(0, len(ok[:N_RUNS]) - (len(main) - n_ex)),
                          n_used=len(ok[:N_RUNS]), complete=len(ok) >= N_RUNS,
                          excl_reasons=sorted(set(x['excluded'] for x in main if x['excluded'])))

cells = []
alpha = {}
for c in PW['cells']:
    rr = use[c['cfg']]
    a = np.array([x['alpha_' + c['path']] for x in rr])
    alpha[c['cell']] = a
    complete = info[c['cfg']]['complete']
    sd = float(np.std(a, ddof=1)) if len(a) > 2 else float('nan')
    ratio = sd / c['sd_pred']
    inb = bool(complete and c['band_lo'] <= ratio <= c['band_hi'])
    cells.append(dict(cell=c['cell'], path=c['path'], cfg=c['cfg'], n=len(a), sd_obs=sd, mean_obs=float(np.mean(a)),
                      sd_pred=c['sd_pred'], sd_law=c['sd_law_mc'], sigma_floor=c['sigma_floor'], ratio=ratio,
                      band=[c['band_lo'], c['band_hi']], in_band=inb, K=c['K'], sd_indep=c['sd_indep'],
                      ratio_indep=sd / c['sd_indep']))

t1 = {}
for D in ('0.25', '0.50'):
    lk, ul = 'log_locked_D%s' % D, 'log_unlocked_D%s' % D
    if info['locked_D%s' % D]['complete'] and info['unlocked_D%s' % D]['complete']:
        R, lo, hi = L.t1_ratio(alpha[lk], alpha[ul], B=20000, seed=2)
    else:
        R, lo, hi = float('nan'), float('nan'), float('nan')
    t1[D] = dict(R=R, lo=lo, hi=hi)
lo_min = min(v['lo'] for v in t1.values())
T1 = bool(np.isfinite(lo_min) and lo_min >= 10)
n_in = sum(c['in_band'] for c in cells)
T2 = n_in >= 7
outcome = 'ĐẠT' if (T1 and T2) else 'KHÔNG ĐẠT'
num = dict(outcome=outcome, T1=T1, T2=T2, t1=t1, t1_lo_min=lo_min, n_in_band=int(n_in), n_cells=len(cells), cells=cells,
           configs=info, n_runs_total=len(rows), n_excluded_total=sum(1 for x in rows if x['excluded']),
           semantics=dict(T_log=PW['T_log'], T_avg=TA, kernel=PW['kernel']))
json.dump(num, open(os.path.join(OUT, 'numbers_k2.json'), 'w', encoding='utf-8'), indent=1, ensure_ascii=False, default=float)

# hình: SD theo K cho hai đường đo — đường luật (Eq. 2 + sàn) khi quét P quanh từng cấu hình, điểm = ô đo
try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    kern = PW['kernel']; fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for ax, path in zip(axs, ('log', 'cvrf')):
        for c in [x for x in PW['cells'] if x['path'] == path]:
            Ps = np.linspace(c['P'] * 0.97, c['P'] * 1.03, 400)
            Ks, Ss = [], []
            for P in Ps:
                n = c['n']; w = c['D'] * P
                K, _ = L.beat_K(c['T'], P, n, kern)
                v = L.var_closed(P, w, n, c['T'], kern) + c['sigma_floor'] ** 2
                Ks.append(K); Ss.append(np.sqrt(v))
            o = np.argsort(Ks)
            ax.plot(np.array(Ks)[o], np.array(Ss)[o], lw=0.6, alpha=0.6, label='Eq. 2 + floor, %s' % c['cfg'])
        for cc in [x for x in cells if x['path'] == path]:
            ax.plot(cc['K'], cc['sd_obs'], 'o' if cc['in_band'] else 'x', ms=6, color='k')
            ax.plot(cc['K'], cc['sd_pred'], 's', mfc='none', color='C3', ms=8)
        ax.set_xscale('symlog', linthresh=0.5); ax.set_yscale('log'); ax.set_xlabel('beat count K')
        ax.set_title({'log': '1 Hz log (reconstructed)', 'cvrf': 'CVRF-synchronous read'}[path], fontsize=9)
    axs[0].set_ylabel('SD of α'); axs[0].legend(fontsize=6)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_k2_sdK.png'), dpi=200)
except Exception as e:  # hình không ảnh hưởng kết cục
    print('fig error', e)
print('K2 outcome:', outcome, 'T1', T1, t1, 'T2', T2, '%d/8' % n_in)
for c in cells:
    print('%-24s n %2d sd_obs %.5f pred %.5f ratio %.3f band [%.3f; %.3f] %s' % (c['cell'], c['n'], c['sd_obs'], c['sd_pred'],
          c['ratio'], c['band'][0], c['band'][1], 'IN' if c['in_band'] else 'OUT'))
