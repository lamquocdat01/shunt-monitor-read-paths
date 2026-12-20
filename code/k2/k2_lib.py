"""k2_lib.py — Đề tài 22, K2 (PREREG v1). Thư viện phân tích, chạy trên PC.

Mô hình đo (khoá trong PREREG_K2_22.md §3):
  y(t) = (h * i)(t): thanh ghi shunt kênh 2 là đầu ra của một bộ lọc tuyến tính h có diện tích 1 (cửa sổ của monitor).
  Một đường đo lấy mẫu y tại các thời điểm t_k với trọng số T (chu kỳ của đường):
      Q_path = T * sum_k (y(t_k) - I_b),   alpha_path = Q_path / Q_full - 1,
  trong đó Q_full = tích phân hình thang của y - I_b trên mọi mẫu thô (~818 Hz), chuẩn nội bộ "đọc đủ nhịp".
  Poisson: T sum_k g(kT+θ) = sum_q G(q/T) e^{i2πqθ/T}  =>  với pha θ đều,
      Var_θ(alpha) = 2 sum_{q>=1} |H(q/T)|^2 sinc^2(q w/T) Δ_n^2(q P/T)          (Eq. 2 của bài, sinc(qκ) -> |H(q/T)|)
  Hộp tỉ lệ κ: |H| = |sinc(qκ)| (đúng Eq. 2). Bộ lọc mũ τ: |H|^2 = 1/(1+(2π q τ/T)^2). H đo ở CHAR.
"""
import json
import numpy as np

I_LSB_A = 8e-3   # 40 µV / 5 mΩ


# ------------------------------------------------------------------ I/O
def load_run(path_npz, path_json=None):
    d = np.load(path_npz)
    meta = json.load(open(path_json)) if path_json else {}
    t = d['t']; I = d['shunt'].astype(float) * I_LSB_A
    cv = (d['mask'] & 1).astype(bool)
    return dict(t=t, I=I, cvrf=cv, bus=d['bus'], meta=meta)


def load_edges(path_csv):
    a = np.genfromtxt(path_csv, delimiter=',', names=True)
    a = np.atleast_1d(a)
    return a['t_on'], a['t_off']


# ------------------------------------------------------------------ transfer functions / kernels
def H2(f, kernel):
    """|H(f)|^2 của cửa sổ monitor. kernel = {'type':'ema','tau':..} | {'type':'box','L':..} (+ 'delay' không ảnh hưởng |H|)."""
    f = np.asarray(f, float)
    if kernel['type'] == 'ema':
        return 1.0 / (1.0 + (2 * np.pi * f * kernel['tau']) ** 2)
    if kernel['type'] == 'box':
        return np.sinc(f * kernel['L']) ** 2
    raise ValueError(kernel)


def step_response(dt, kernel):
    """Đáp ứng bậc đơn vị tại thời gian dt sau bậc (đã trừ delay)."""
    dt = np.asarray(dt, float) - kernel.get('delay', 0.0)
    out = np.zeros_like(dt)
    pos = dt > 0
    if kernel['type'] == 'ema':
        out[pos] = 1 - np.exp(-dt[pos] / kernel['tau'])
    else:
        out[pos] = np.minimum(dt[pos] / kernel['L'], 1.0)
    return out


def filtered_pulses(t, on, off, kernel):
    """y(t) cho dòng chuẩn hoá 0/1 với các xung [on_i, off_i]."""
    y = np.zeros_like(np.asarray(t, float))
    for a, b in zip(on, off):
        y += step_response(t - a, kernel) - step_response(t - b, kernel)
    return y


def fit_kernel(t, I, on, off, win=3.0):
    """Khớp cửa sổ trên các sườn bậc tải (CHAR). Trả hai mô hình + RMS; quy tắc chọn: RMS nhỏ hơn."""
    from scipy.optimize import least_squares
    # mức nền và mức bật: trung vị vùng ổn định
    segs = []
    for a, b in zip(on, off):
        segs.append((a, +1)); segs.append((b, -1))
    res = {}
    for typ, p0, lo, hi in (('ema', [0.4, 0.001], [0.01, -0.01], [3.0, 0.05]),
                            ('box', [0.42, 0.001], [0.05, -0.01], [3.0, 0.05])):
        def resid(p):
            k = {'type': typ, ('tau' if typ == 'ema' else 'L'): p[0], 'delay': p[1]}
            r = []
            for te, sgn in segs:
                m = (t > te - 0.5) & (t < te + win)
                pre = (t > te - 1.5) & (t < te - 0.05)
                post = (t > te + win - 0.6) & (t < te + win)
                if m.sum() < 50 or pre.sum() < 10 or post.sum() < 10:
                    continue
                y0, y1 = np.median(I[pre]), np.median(I[post])
                model = y0 + (y1 - y0) * step_response(t[m] - te, k)
                r.append(I[m] - model)
            return np.concatenate(r)
        sol = least_squares(resid, p0, bounds=(lo, hi))
        rms = float(np.sqrt(np.mean(sol.fun ** 2)))
        res[typ] = dict(type=typ, param=float(sol.x[0]), delay=float(sol.x[1]), rms_A=rms, n=int(len(sol.fun)))
    best = min(res, key=lambda k: res[k]['rms_A'])
    kb = res[best]
    kernel = {'type': best, ('tau' if best == 'ema' else 'L'): kb['param'], 'delay': kb['delay']}
    return kernel, res


# ------------------------------------------------------------------ path estimators on a measured run
def value_at(t, I, tq):
    """Giá trị thanh ghi mới nhất đọc trước thời điểm tq (bộ log đọc tức thời)."""
    idx = np.searchsorted(t, tq, side='right') - 1
    ok = idx >= 0
    out = np.full(len(tq), np.nan)
    out[ok] = I[idx[ok]]
    return out


def run_alphas(run, on, off, sem, margin=3.0, base_pre=(8.5, 3.5), base_post=(3.5, 6.5), kernel=None):
    """alpha của đường log 1 Hz (tái tạo) và đường đồng bộ CVRF cho một run. sem: T_log, phi0, lag, T_avg."""
    t, I, cv = run['t'], run['I'], run['cvrf']
    A, B = on[0] - margin, off[-1] + margin
    bm = ((t > on[0] - base_pre[0]) & (t < on[0] - base_pre[1])) | ((t > off[-1] + base_post[0]) & (t < off[-1] + base_post[1]))
    Ib = float(np.mean(I[bm]))
    m = (t >= A) & (t <= B)
    tt, yy = t[m], I[m] - Ib
    Qfull = float(np.trapz(yy, tt))
    # log: lưới tick toàn cục φ0 + j T_log
    TL = sem['T_log']
    j0, j1 = np.ceil((A - sem['phi0']) / TL), np.floor((B - sem['phi0']) / TL)
    ticks = sem['phi0'] + np.arange(j0, j1 + 1) * TL
    ylog = value_at(t, I, ticks - sem.get('lag', 0.0)) - Ib
    Qlog = float(TL * np.nansum(ylog))
    # CVRF: mẫu shunt đọc ngay sau lần thấy cờ CVRF, trọng số T_avg
    ci = np.nonzero(cv & m)[0]
    Qcv = float(sem['T_avg'] * np.sum(I[ci] - Ib))
    gaps = np.diff(t[m]).max() if m.sum() > 1 else np.inf
    cgaps = np.diff(t[ci]).max() if len(ci) > 1 else np.inf
    out = dict(alpha_log=Qlog / Qfull - 1, alpha_cvrf=Qcv / Qfull - 1, Qfull=Qfull, Ib=Ib, n_ticks=int(len(ticks)),
               n_cvrf=int(len(ci)), max_gap_s=float(gaps), max_cvrf_gap_s=float(cgaps),
               dI_est=float(Qfull / np.sum(off - on)), L_int=float(B - A))
    if kernel is not None:
        # α của luật tại ĐÚNG các thời điểm lấy mẫu của run (tick, CVRF) với sườn đo được, xung chữ nhật lý tưởng
        ts = np.linspace(A, B, int((B - A) * 2000) + 1)
        ys = filtered_pulses(ts, on, off, kernel)
        qf = np.trapz(ys, ts)
        out['alpha_log_sim'] = float(TL * filtered_pulses(ticks, on, off, kernel).sum() / qf - 1)
        out['alpha_cvrf_sim'] = float(sem['T_avg'] * filtered_pulses(t[ci], on, off, kernel).sum() / qf - 1)
        out['resid_log'] = out['alpha_log'] - out['alpha_log_sim']
        out['resid_cvrf'] = out['alpha_cvrf'] - out['alpha_cvrf_sim']
    return out


# ------------------------------------------------------------------ prediction (law)
def delta_n(y, n):
    """Δ_n(y) = sin(π n y) / (n sin(π y)), tính qua y mod 1 (tránh bẫy số ở cộng hưởng, R2 #20)."""
    y = np.asarray(y, float)
    r = y - np.round(y)
    out = np.ones_like(r)
    nz = np.abs(r) > 1e-12
    out[nz] = np.sin(np.pi * n * r[nz]) / (n * np.sin(np.pi * r[nz]))
    return out   # chỉ dùng Δ_n², dấu (−1)^{m(n−1)} không ảnh hưởng


def var_closed(P, w, n, T, kernel, qmax=400):
    """Eq. 2 tổng quát: 2 Σ |H(q/T)|² sinc²(q w/T) Δ_n²(q P/T)."""
    q = np.arange(1, qmax + 1)
    return float(2 * np.sum(H2(q / T, kernel) * np.sinc(q * w / T) ** 2 * delta_n(q * P / T, n) ** 2))


def alpha_sim(P, w, n, T, kernel, theta, margin=3.0):
    """alpha mô phỏng với pha θ (vị trí lưới mẫu so với xung đầu), dòng chuẩn hoá, xung chữ nhật lý tưởng."""
    on = np.arange(n) * P
    off = on + w
    A, B = -margin, off[-1] + margin
    k0, k1 = np.ceil((A - theta) / T), np.floor((B - theta) / T)
    tk = theta + np.arange(k0, k1 + 1) * T
    y = filtered_pulses(tk, on, off, kernel)
    return T * y.sum() / (n * w) - 1


def sd_pred_mc(P, w, n, T, kernel, n_theta=2000, seed=0):
    rng = np.random.default_rng(seed)
    a = np.array([alpha_sim(P, w, n, T, kernel, rng.uniform(0, T)) for _ in range(n_theta)])
    return float(np.std(a)), a


def beat_K(T, P, n, kernel, share=0.1, a_max=12):
    """K = n · min_a |a P/T − round(a P/T)| trên các hài lấy mẫu a có |H(a/T)|² ≥ share·|H(1/T)|².
    (Tương đương N|bρ − a| của bài với N = L/T cửa sổ, ρ = T/P.)"""
    h1 = H2(1.0 / T, kernel)
    best, arg = np.inf, None
    for a in range(1, a_max + 1):
        if H2(a / T, kernel) < share * h1:
            continue
        y = a * P / T
        K = n * abs(y - round(y))
        if K < best:
            best, arg = K, a
    return float(best), arg


# ------------------------------------------------------------------ alternative hypotheses (power)
def alpha_sim_indep(P, w, n, T, rng):
    """Model 1: mỗi mẫu log là một phép thử độc lập (vị trí ngẫu nhiên đều trong chu kỳ tải)."""
    N = int(round((n * P + 6) / T))
    hits = rng.uniform(0, P, N) < w
    return T * hits.sum() / (n * w) - 1


def alpha_sim_mean_second(P, w, n, T, theta):
    """H_mean: mẫu log là trung bình của giây trước đó (hộp κ = 1) → phủ liền."""
    return alpha_sim(P, w, n, T, {'type': 'box', 'L': T, 'delay': 0.0}, theta)


# ------------------------------------------------------------------ floor
def floor_from_runs(rows, path):
    """σ_floor (PREREG §4.4): 15 run CHAR có tải xung. Phần dư r = α_obs − α_luật(thời điểm thật). Sàn tuyệt đối
    ν = Var(r · Q_full) / L_int (A²·s² trên một giây khoảng tích phân) — lượng tử hoá, nhiễu, sai khác dạng xung, sai số nhân."""
    x = np.array([r['resid_' + path] * r['Qfull'] for r in rows])
    Lm = float(np.mean([r['L_int'] for r in rows]))
    return dict(nu=float(np.var(x, ddof=1) / Lm), n=int(len(x)), L_int=Lm, sd_resid_rel=float(np.std([r['resid_' + path] for r in rows], ddof=1)),
                mean_resid_rel=float(np.mean([r['resid_' + path] for r in rows])))


def sigma_floor(fl, P, w, n, dI, margin=3.0):
    """σ_floor tương đối cho một ô: sqrt(ν · L_int) / (ΔI n w), L_int = (n−1)P + w + 2·margin."""
    L_int = (n - 1) * P + w + 2 * margin
    return float(np.sqrt(fl['nu'] * L_int) / (dI * n * w))


# ------------------------------------------------------------------ bands, T1, T2
def band_mc(alpha_law, sd_fl, n_runs=30, B=20000, n_floor=15, seed=1, sd_pred=None):
    """Khoảng 95 % của SD_obs/SD_pred với n_runs run: α = phần luật (lấy lại từ phân bố pha mô phỏng) + sàn Gauss;
    σ_floor rút từ phân bố của ước lượng 15 run (χ² 14 bậc tự do)."""
    rng = np.random.default_rng(seed)
    alpha_law = np.asarray(alpha_law) - np.mean(alpha_law)
    if sd_pred is None:
        sd_pred = float(np.sqrt(np.var(alpha_law) + sd_fl ** 2))
    r = np.empty(B)
    for b in range(B):
        sfl = sd_fl * np.sqrt((n_floor - 1) / rng.chisquare(n_floor - 1))
        a = rng.choice(alpha_law, n_runs) + rng.normal(0, sfl, n_runs)
        r[b] = np.std(a, ddof=1) / sd_pred
    return [float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))], sd_pred


def t1_ratio(a_lock, a_unlock, B=10000, seed=2):
    rng = np.random.default_rng(seed)
    a_lock, a_unlock = np.asarray(a_lock), np.asarray(a_unlock)
    R = np.std(a_lock, ddof=1) / np.std(a_unlock, ddof=1)
    bs = np.array([np.std(rng.choice(a_lock, len(a_lock)), ddof=1) / np.std(rng.choice(a_unlock, len(a_unlock)), ddof=1)
                   for _ in range(B)])
    return float(R), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
