# -*- coding: utf-8 -*-
"""K0 (đề tài 22, P2E) — logger hỏi vòng giả lập trên dump sẵn có. Thư viện thuần, không I/O với rig.

Mô hình (Model 2 thưa hoá, xung chữ nhật; không có số hạng dạng xung):
  * INA219 chuyển đổi liên tục: cửa sổ shunt k = [s_k, s_k + T_c), nhãn sẵn sàng r_k (cách s_k một hằng số).
  * Logger hỏi thanh ghi lúc p_j = r_0 + ψ + j·T_poll và giữ chuyển đổi MỚI NHẤT đã sẵn sàng:
      c(j) = max{k : r_k ≤ p_j}  (hỏi hai lần giữa hai chuyển đổi thì giữ cùng một chuyển đổi hai lần).
  * Năng lượng biên theo thực hành logger: Q = T_poll · Σ_j (I_c(j) − I_off). α = Q / ((I_on − I_off)·Σw) − 1.
  * Với dòng chữ nhật, I_k − I_off = ΔI · O_k / T_c, O_k = |[s_k, s_k + T_c) ∩ train|, nên
      α(θ, ψ) = (T_poll / T_c) · Σ_j O_c(j)(θ) / (n·w) − 1,
    θ = dịch đều của cả tập cửa sổ so với train (pha tải so với INA, đều trên [0, T_r)),
    ψ = pha logger so với INA (đều trên [0, T_poll), độc lập với θ).
  * SD_pred² = Var_{θ,ψ} α + SD_noise,poll²;  κ_eff = T_c / T_poll.
  * T_poll = T_r ⇒ mỗi lần hỏi giữ đúng một chuyển đổi ⇒ trùng Model 2 hiện có.
    T_poll = m·T_r ⇒ lược tuần hoàn chu kỳ T_poll ⇒ dạng Fourier của Model 2 với T_r → T_poll.
Tập chuyển đổi được giữ chỉ phụ thuộc ψ (dịch θ dời cả cửa sổ và nhãn r_k), nên
  α(θ, ψ) = (T_poll/T_c)/(n w) · Σ_k m_k(ψ) A_k(θ) − 1,  A_k(θ) = O_k(θ), m_k(ψ) = số lần chuyển đổi k được giữ.
"""
import math

import numpy as np

TPOLLS_US = (155000.0, 500000.0, 1000000.0)


def S_rect(x, t0, P, w, n):
    """Thời gian-bật tích luỹ của train chữ nhật n xung [t0 + jP, t0 + jP + w) từ −∞ tới x (µs)."""
    u = np.clip(np.asarray(x, float) - t0, 0.0, None)
    q = np.minimum(np.floor(u / P), n - 1)
    return q * w + np.minimum(u - q * P, w)


def multiplicity(ready, Tpoll, psis):
    """m[i, k] = số lần chuyển đổi k được giữ khi pha logger = psis[i]. Hỏi từ r_0 + ψ tới r_last (lần hỏi sau
    r_last giữ chuyển đổi ngoài dump, nằm sau train, đóng góp 0 — xem điều kiện biên trong PREREG K0)."""
    r = np.asarray(ready, float)
    psis = np.atleast_1d(np.asarray(psis, float))
    m = np.zeros((psis.size, r.size))
    for i, ps in enumerate(psis):
        p = np.arange(r[0] + ps, r[-1] + 1e-9, Tpoll)
        c = np.searchsorted(r, p, side="right") - 1
        c = c[c >= 0]
        np.add.at(m[i], c, 1.0)
    return m


def overlap_table(starts, Tc, t0, P, w, n, thetas):
    """A[t, k] = |[s_k + θ_t, s_k + θ_t + T_c) ∩ train|."""
    s = np.asarray(starts, float)[None, :] + np.asarray(thetas, float)[:, None]
    return S_rect(s + Tc, t0, P, w, n) - S_rect(s, t0, P, w, n)


def alpha_grid(starts, ready, Tc, Tr, Tpoll, t0, P, w, n, n_th=256, n_psi=512):
    """α trên lưới giữa ô (θ, ψ) ∈ [0, T_r) × [0, T_poll); trả mảng (n_th, n_psi)."""
    th = (np.arange(n_th) + 0.5) / n_th * Tr
    ps = (np.arange(n_psi) + 0.5) / n_psi * Tpoll
    A = overlap_table(starts, Tc, t0, P, w, n, th)          # (n_th, K)
    M = multiplicity(ready, Tpoll, ps)                      # (n_psi, K)
    return (Tpoll / Tc) * (A @ M.T) / (n * w) - 1.0


def var_poll(starts, ready, Tc, Tr, Tpoll, t0, P, w, n, n_th=256, n_psi=512):
    return float(np.var(alpha_grid(starts, ready, Tc, Tr, Tpoll, t0, P, w, n, n_th, n_psi)))


def ideal_geometry(Tr, Tpoll, P, w, n, margin_before=3.0e6, margin_after=0.5e6):
    """Cửa sổ lý tưởng (chu kỳ T_r) quanh train bắt đầu ở 0, phủ giống dump thật (≈ 3,3 s trước, ≈ 0,5 s sau)."""
    span = (n - 1) * P + w
    k = np.arange(-int(math.ceil(margin_before / Tr)), int(math.ceil((span + margin_after) / Tr)) + 1)
    starts = k * Tr
    ready = starts + Tr            # hằng số dời; ψ đều nên không ảnh hưởng
    return starts, ready


def sd_noise_poll(n, P, w, Tr, Tpoll, sigma_conv_uV=2.89, r_sh=0.100, i_on=0.127, off_s=10.0, plat_s=10.0):
    """SD nhiễu chuyển đổi của α_poll: như model_shape.sd_noise (E1), với trọng số T_poll và số mẫu giữ
    n_W = (span + 2 T_r) / T_poll."""
    Tc = Tr / 2
    sr = sigma_conv_uV * 1e-6 / (r_sh * i_on)
    nW = ((n - 1) * P + w + 2 * Tr) / Tpoll
    n_off = int(off_s * 1e6 / Tr)
    n_pl = int((plat_s * 1e6 - Tc) / Tr)
    g = Tpoll / (n * w)
    return math.sqrt(sr ** 2 * (g ** 2 * nW + (1 - g * nW) ** 2 / n_off + 1.0 / n_pl))


# ───────────── từng run thật (Run của p2c_lib) ─────────────
def run_geometry(R):
    """starts = nhãn CNVR làm trơn − T_r (như analyze_e1b); ready = nhãn làm trơn. Chỉ chuyển đổi có trong dump."""
    return R.t_fit - R.Tr, R.t_fit.copy()


def alpha_poll_observed(R, Tpoll, psi):
    """α của logger hỏi vòng trên dòng THẬT của run R (pha ψ do luật ghi trước). Lần hỏi được tính khi cửa sổ giữ
    chồng [t0 − T_r, t1 + T_r] (như M3 của E1)."""
    starts, ready = run_geometry(R)
    Tc = 0.5 * R.Tr
    p = np.arange(ready[0] + psi, ready[-1] + 1e-9, Tpoll)
    c = np.searchsorted(ready, p, side="right") - 1
    c = c[c >= 0]
    keep = (starts[c] < R.t1 + R.Tr) & (starts[c] + Tc > R.t0 - R.Tr)
    c = c[keep]
    Q = Tpoll * float(np.sum(R.I[c] - R.I_off))
    Qref = (R.I_plat - R.I_off) * R.sum_on
    return Q / Qref - 1.0, int(c.size)


def var_poll_run(R, Tpoll, n_th=256, n_psi=512):
    starts, ready = run_geometry(R)
    return var_poll(starts, ready, 0.5 * R.Tr, R.Tr, Tpoll, R.t0, R.P, R.w, R.n, n_th, n_psi)


# ───────────── mô phỏng miền thời gian trực tiếp (tự kiểm C2) ─────────────
def direct_sim(rng, Tr, Tc, Tpoll, P, w, n, n_draw, dt=10.0):
    """Độc lập với alpha_grid: rời rạc hoá dòng trên lưới dt, chuyển đổi tuần hoàn, vòng hỏi tường minh.
    θ ~ U[0, T_r), ψ ~ U[0, T_poll) liên tục. Trả mảng α (n_draw)."""
    span = (n - 1) * P + w
    lo, hi = -3.0e6, span + 0.5e6 + 2 * Tr
    t = np.arange(lo, hi, dt) + dt / 2
    j = np.floor(t / P)
    on = ((j >= 0) & (j < n) & (t - j * P < w)).astype(float)
    cs = np.concatenate([[0.0], np.cumsum(on) * dt])

    def integ(a, b):                       # ∫ on trên [a, b) theo tổng mẫu có tâm trong khoảng
        ia = np.clip(np.ceil((a - lo - dt / 2) / dt).astype(np.int64), 0, t.size)
        ib = np.clip(np.ceil((b - lo - dt / 2) / dt).astype(np.int64), 0, t.size)
        return cs[ib] - cs[ia]

    out = np.empty(n_draw)
    kk = np.arange(-int(3.0e6 // Tr), int((span + 0.5e6) // Tr) + 1)
    for d in range(n_draw):
        th = rng.uniform(0, Tr)
        ps = rng.uniform(0, Tpoll)
        s = kk * Tr + th
        r = s + Tr
        pj = np.arange(r[0] + ps, r[-1] + 1e-9, Tpoll)
        c = np.searchsorted(r, pj, side="right") - 1
        tot = float(np.sum(integ(s[c], s[c] + Tc)))
        out[d] = (Tpoll / Tc) * tot / (n * w) - 1.0
    return out
