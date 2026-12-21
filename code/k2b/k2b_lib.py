"""k2b_lib.py — Đề tài 22, K2b (PREREG_K2B_22). Bổ sung cho code/k2/k2_lib.py (đã tag, không sửa).
α_path = Q_log/Q_full − 1, Q_log = T̄·Σ(I_sysfs − I_b) với các dòng của LOGGER THẬT, T̄ = nhịp trung bình của chính các dòng đó;
Q_full = tích phân hình thang của bản ghi thô ~820 Hz (chuẩn nội bộ, cùng thanh ghi)."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'k2'))
import k2_lib as L

LSB = 0.008
MARGIN = 3.0


def load(d, lab):
    r = L.load_run(os.path.join(d, lab + '.npz'), os.path.join(d, lab + '.json'))
    on, off = L.load_edges(os.path.join(d, lab + '_edges.csv'))
    lg = np.atleast_2d(np.genfromtxt(os.path.join(d, lab + '_log.csv'), delimiter=','))
    return r, on, off, lg


def alpha_run(r, on, off, lg, kernel):
    t, I = r['t'], r['I']
    A, B = on[0] - MARGIN, off[-1] + MARGIN
    bm = ((t > on[0] - 8.5) & (t < on[0] - 3.5)) | ((t > off[-1] + 3.5) & (t < off[-1] + 6.5))
    Ib = float(I[bm].mean())
    m = (t >= A) & (t <= B)
    qf = float(np.trapz(I[m] - Ib, t[m]))
    k = (lg[:, 0] >= A) & (lg[:, 0] <= B)
    ta, tb, v = lg[k, 0], lg[k, 1], lg[k, 2] / 1000.0
    T = float((ta[-1] - ta[0]) / (len(ta) - 1))
    al = T * float(np.sum(v - Ib)) / qf - 1
    # công thức tại đúng tick và sườn thật, xung chữ nhật, nhân K2 (không khớp gì với K2b)
    ts = np.linspace(A, B, int((B - A) * 1000) + 1)
    q0 = np.trapz(L.filtered_pulses(ts, on, off, kernel), ts)
    sim = T * float(L.filtered_pulses(ta, on, off, kernel).sum()) / q0 - 1
    # đối chiếu dòng log với bản ghi thô: khoảng cách nhỏ nhất tới các mẫu thô trong [ta − 3 ms, tb + 3 ms]
    dev = []
    for a, b, x in zip(ta, tb, v):
        i0, i1 = np.searchsorted(t, [a - 0.003, b + 0.003])
        dev.append(np.min(np.abs(I[i0:i1] - x)) if i1 > i0 else np.nan)
    dev = np.array(dev)
    return dict(alpha=al, alpha_sim=sim, Qfull=qf, Ib=Ib, T_run=T, n_ticks=int(len(ta)), phase=float(((ta[0] - on[0]) / T) % 1),
                max_tick_gap=float(np.diff(ta).max()), max_raw_gap=float(np.diff(t[m]).max()),
                log_raw_maxdev_A=float(np.nanmax(dev)) if np.isfinite(dev).any() else float('inf'),
                log_raw_exact=float(np.nanmean(dev < 1e-9)), L_int=float(B - A))


def exclusions(meta, a, on, cfg):
    """Luật loại run, PREREG_K2B §7."""
    ex = []
    ssh = [meta.get('ssh0'), meta.get('mid', {}).get('ssh'), meta.get('ssh1')]
    if any(s != 0 for s in ssh): ex.append('ssh')
    if meta.get('journal_maint') or meta.get('maint0') or meta.get('maint1'): ex.append('maint')
    if max(meta['temps1'].get('tj-thermal', 0), meta.get('mid', {}).get('temps', {}).get('tj-thermal', 0)) > 85: ex.append('temp')
    if a['max_raw_gap'] > 0.1: ex.append('gap')
    if meta['cfg0'] != cfg or meta['cfg1'] != cfg: ex.append('config')
    if meta['rc'] != 0 or len(on) != meta['n']: ex.append('load')
    if a['max_tick_gap'] > 1.2: ex.append('logger')
    if a['log_raw_maxdev_A'] > 3 * LSB + 1e-9: ex.append('race')
    return ';'.join(ex)


def floor_nu(groups):
    """Sàn độc lập (PREREG §4): các run lặp CÙNG PHA. ν = phương sai trong nhóm của α·Q_full, gộp, chia L_int. Không dùng công thức."""
    ss, dof, Ls = 0.0, 0, []
    for g in groups:
        x = np.array([y['alpha'] for y in g]) * np.mean([y['Qfull'] for y in g])
        ss += float(np.sum((x - x.mean()) ** 2)); dof += len(x) - 1
        Ls += [y['L_int'] for y in g]
    return dict(nu=ss / dof / float(np.mean(Ls)), dof=dof)


def sigma_floor(fl, P, w, n, dI):
    return float(np.sqrt(fl['nu'] * ((n - 1) * P + w + 2 * MARGIN)) / (dI * n * w))


def v_env(P, w, n, T, kernel, qmax=60):
    q = np.arange(1, qmax + 1); x = q * w / T
    env = np.minimum(1.0, 1.0 / (np.pi * x)) ** 2
    return float(2 * np.sum(L.H2(q / T, kernel) * env * L.delta_n(q * P / T, n) ** 2))


def corr_slope(x, y):
    x, y = np.asarray(x), np.asarray(y)
    return float(np.corrcoef(x, y)[0, 1]), float(np.polyfit(x, y, 1)[0])


def r_boot(a, b, B, rng):
    ia = rng.integers(0, len(a), (B, len(a))); ib = rng.integers(0, len(b), (B, len(b)))
    s = np.std(np.asarray(a)[ia], axis=1, ddof=1) / np.std(np.asarray(b)[ib], axis=1, ddof=1)
    return [float(np.percentile(s, 2.5)), float(np.percentile(s, 97.5))]
