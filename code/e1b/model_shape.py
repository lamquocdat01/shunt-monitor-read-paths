# -*- coding: utf-8 -*-
"""model_shape.py — Đề tài 22, mini-E1b (P2D, CP2c2 QĐ 2). Model 2 cho xung có dạng h(t) = 1 + a·e^{−t/τ} trên
[0, w) (0 ngoài xung), thay cho xung chữ nhật.

α = (T_r/T_c)·Σ_k ∫_{cửa sổ k} g(t) dt / (n·w) − 1, g = Σ_j h(t − t0 − jP); mọi cửa sổ giao train đều được đếm;
tham chiếu là I_on (plateau), nên chuẩn hoá theo n·w (không theo diện tích của h). Pha θ đều trên [0, T_r).

Hai đường tính độc lập:
  * miền thời gian (cửa sổ thật của từng run): hàm tích luỹ C(u) = u + aτ(1 − e^{−u/τ}) — `alpha_theta`, `var_m2h`;
  * Fourier (lược cửa sổ tuần hoàn vô hạn): Var = 2 Σ_{q≥1} sinc²(qκ)·|Ĥ_w(q/T_r)|²·Δ_n²(qP/T_r),
    Ĥ_w(f) = (1/w)∫_0^w h(t) e^{−2πift} dt — `var_fourier`. a = 0 ⇒ Ĥ_w = sinc(fw) (Model 2 chữ nhật).
Đơn vị thời gian tuỳ ý nhưng nhất quán (µs trong mọi script E1b)."""
import math

import numpy as np


def S_cum(x, t0, P, w, n, a=0.0, tau=1.0):
    """Tích luỹ (theo trọng số h) của train n xung [t0 + jP, t0 + jP + w) từ −∞ tới x."""
    u = np.clip(np.asarray(x, float) - t0, 0.0, None)
    q = np.minimum(np.floor(u / P), n - 1)
    r = np.minimum(u - q * P, w)
    if a == 0.0:
        return q * w + r
    Cw = w + a * tau * (1.0 - math.exp(-w / tau))
    return q * Cw + r + a * tau * (1.0 - np.exp(-r / tau))


def alpha_theta(starts, t0, P, w, n, Tc, Tr, a=0.0, tau=1.0, n_theta=2048):
    """r(θ) cho tập cửa sổ [s_k + θ, s_k + θ + T_c), θ = (i + ½)T_r/n_theta (quy tắc trung điểm). Trả mảng."""
    s = np.asarray(starts, float)
    th = (np.arange(n_theta) + 0.5) / n_theta * Tr
    tot = np.zeros(n_theta)
    for i0 in range(0, len(s), 64):
        u = s[i0:i0 + 64][None, :] + th[:, None]
        tot += np.sum(S_cum(u + Tc, t0, P, w, n, a, tau) - S_cum(u, t0, P, w, n, a, tau), axis=1)
    return (Tr / Tc) * tot / (n * w) - 1.0


def var_m2h(starts, t0, P, w, n, Tc, Tr, a=0.0, tau=1.0, n_theta=2048):
    return float(np.var(alpha_theta(starts, t0, P, w, n, Tc, Tr, a, tau, n_theta)))


def nominal_starts(P, w, n, Tr):
    """Lược danh định phủ [−2T_r, span + 2T_r] (mọi cửa sổ có thể giao train ở mọi θ)."""
    span = (n - 1) * P + w
    k = np.arange(-3, int(math.ceil((span + 2 * Tr) / Tr)) + 2)
    return k * Tr


def H_w(f, w, a=0.0, tau=1.0):
    """Ĥ_w(f) = (1/w) ∫_0^w (1 + a e^{−t/τ}) e^{−2πift} dt (phức)."""
    f = np.asarray(f, float)
    z = 2j * np.pi * f
    with np.errstate(invalid="ignore", divide="ignore"):
        rect = np.where(f == 0, w, (1 - np.exp(-z * w)) / np.where(f == 0, 1, z))
    out = rect
    if a != 0.0:
        b = 1.0 / tau + z
        out = out + a * (1 - np.exp(-b * w)) / b
    return out / w


def Delta_N(y, n):
    y = np.asarray(y, float)
    s = np.sin(np.pi * y)
    out = np.ones_like(y)
    m = np.abs(s) > 1e-12
    out[m] = np.sin(np.pi * n * y[m]) / (n * s[m])
    return out


def var_fourier(w, P, Tc, Tr, n, a=0.0, tau=1.0, Q=20000):
    q = np.arange(1, Q + 1)
    kap = Tc / Tr
    return float(2 * np.sum(np.sinc(q * kap) ** 2 * np.abs(H_w(q / Tr, w, a, tau)) ** 2 * Delta_N(q * P / Tr, n) ** 2))


def sd_noise(n, P, w, Tr, sigma_conv_uV=2.89, r_sh=0.100, i_on=0.127, off_s=10.0, plat_s=10.0):
    """SD nhiễu chuyển đổi của α (công thức của make_e1_grid_final / make_e1b_grid_draft)."""
    Tc = Tr / 2
    sr = sigma_conv_uV * 1e-6 / (r_sh * i_on)
    nW = int(((n - 1) * P + w + 2 * Tr) / Tr)
    n_off = int(off_s * 1e6 / Tr)
    n_pl = int((plat_s * 1e6 - Tc) / Tr)
    g = Tr / (n * w)
    return math.sqrt(sr ** 2 * (g ** 2 * nW + (1 - g * nW) ** 2 / n_off + 1.0 / n_pl))


def direct_sim(rng, P, w, n, Tc, Tr, a, tau, n_phase, dt=5.0):
    """Mô phỏng miền thời gian TRỰC TIẾP (không dùng C(u)): rời rạc hoá dòng g(t) trên lưới dt, cửa sổ = tổng mẫu
    có tâm trong cửa sổ × dt; pha θ ngẫu nhiên đều. Trả mảng α (n_phase)."""
    span = (n - 1) * P + w
    t = np.arange(-2 * Tr, span + 2 * Tr, dt) + dt / 2
    j = np.floor(t / P)
    r = t - j * P
    on = (j >= 0) & (j < n) & (r < w)
    g = np.where(on, 1.0 + a * np.exp(-np.where(on, r, 0.0) / tau), 0.0)
    cs = np.concatenate([[0.0], np.cumsum(g) * dt])           # cs[i] = ∫ trước mẫu i
    t_first = t[0] - dt / 2
    ks = np.arange(-3, int(math.ceil((span + 2 * Tr) / Tr)) + 2)
    th = rng.uniform(0, Tr, n_phase)
    out = np.empty(n_phase)
    for i0 in range(0, n_phase, 2000):
        s = ks[None, :] * Tr + th[i0:i0 + 2000, None]
        ia = np.clip(np.ceil((s - t_first) / dt - 0.5), 0, len(t)).astype(np.int64)        # mẫu có tâm ≥ s
        ib = np.clip(np.ceil((s + Tc - t_first) / dt - 0.5), 0, len(t)).astype(np.int64)
        out[i0:i0 + 2000] = (Tr / Tc) * np.sum(cs[ib] - cs[ia], axis=1) / (n * w) - 1.0
    return out
