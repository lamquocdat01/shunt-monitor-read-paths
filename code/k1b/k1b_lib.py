# -*- coding: utf-8 -*-
"""K1b (đề tài 22, P3R) — thư viện thuần: lưới, mô hình mean α = q0/w + c, tiêu chí T1–T3, công suất. Theo PREREG_K1B_22.

Câu hỏi (CP3 QĐ 3): ở κ ≈ 1 (0x387F), mỗi xung có điện tích thừa cố định q0 (tính bằng ms × ΔI) so với chuẩn chữ nhật
ΔI·Σt_on, nên mean α_j = q0 / w_j + c?

Tiêu chí (trên 5 ô độ rộng W08…W60, mỗi ô 15 run hợp lệ đầu tiên; ô thiếu 15 run ⇒ KHÔNG ĐẠT):
  m_j = mean α, se_j = SD/√n; WLS trọng số 1/se_j².
  Mô hình A: m = q0·(1/w) + c;  Mô hình B: m = c (lệch hằng).
  T1: ΔBIC = χ²_B − χ²_A − ln 5 ≥ 10  VÀ  R²_w = 1 − χ²_A/χ²_B ≥ 0,90.
  T2: 0,45 ≤ q0 ≤ 0,70 ms (ước lượng điểm).
  T3: |c| ≤ 0,003 (ước lượng điểm).
  ĐẠT ⇔ T1 ∧ T2 ∧ T3.
"""
import math

import numpy as np

CFG = "0x387F"
CFG_STD = "0x3FFF"
TAU_SRC_MS = 2.75            # CHAR P2/e1b/floor_params.json (τ của vọt dòng lúc bật)
DUTY_MAIN = 0.175            # như ô L của K1
TRAIN_S = 60.0
REPS = 15
SEED = 25
WIDTH_CELLS = ("k1b_W08", "k1b_W13", "k1b_W22", "k1b_W36", "k1b_W60")
DBIC_MIN, R2_MIN = 10.0, 0.90
Q0_BAND = (0.45, 0.70)       # ms
C_MAX = 0.003
K1_U = dict(w_ms=20.019, gap_us=503812, n_pulses=115, D_actual_pct=3.821652403, mean_alpha_K1=0.029680)


def grid_rows(tr_us=66730.117865735):
    """8 ô: 5 độ rộng (duty 17,5 %), 2 ô w = 13 ms khoảng nghỉ ngắn/dài, 1 ô lặp 387F_U của K1."""
    rows = []

    def add(pid, role, w_ms, gap_us, n=None):
        P = w_ms * 1e3 + gap_us
        n = int(round(TRAIN_S * 1e6 / P)) if n is None else int(n)
        rows.append(dict(point_id=pid, cfg=CFG, role=role, w_ms=w_ms, gap_us=int(round(gap_us)), P_us=round(P, 3),
                         n_pulses=n, D_actual_pct=round(100 * w_ms * 1e3 / P, 6), gap_over_tau=round(gap_us / 1e3 / TAU_SRC_MS, 2),
                         train_s=round(((n - 1) * P + w_ms * 1e3) / 1e6, 3), runs=REPS, Tr_us=tr_us))
    for pid, w in zip(WIDTH_CELLS, (8.0, 13.0, 22.0, 36.0, 60.0)):
        add(pid, "width", w, w * 1e3 * (1 / DUTY_MAIN - 1))
    add("k1b_G13S", "gap_short", 13.0, 40000)
    add("k1b_G13L", "gap_long", 13.0, 300000)
    add("k1b_R387FU", "repeat_K1", K1_U["w_ms"], K1_U["gap_us"], K1_U["n_pulses"])
    return rows


def fit_models(w_ms, m, se):
    """WLS. Trả dict q0 (ms), c, se_q0, se_c, chi2_A, chi2_B, dBIC, R2w, cov."""
    w_ms, m, se = (np.asarray(x, float) for x in (w_ms, m, se))
    W = 1.0 / se ** 2
    X = np.vstack([1.0 / w_ms, np.ones_like(w_ms)]).T
    A = X.T @ (W[:, None] * X)
    cov = np.linalg.inv(A)
    beta = cov @ (X.T @ (W * m))
    chi2A = float(np.sum(W * (m - X @ beta) ** 2))
    cB = float(np.sum(W * m) / np.sum(W))
    chi2B = float(np.sum(W * (m - cB) ** 2))
    n = len(m)
    return dict(q0_ms=float(beta[0]), c=float(beta[1]), se_q0_ms=float(math.sqrt(cov[0, 0])), se_c=float(math.sqrt(cov[1, 1])),
                chi2_A=chi2A, chi2_B=chi2B, c_B=cB, dBIC=chi2B - chi2A - math.log(n), R2w=1.0 - chi2A / chi2B if chi2B > 0 else float("nan"),
                dof_A=n - 2)


def criteria(fit):
    t1 = fit["dBIC"] >= DBIC_MIN and fit["R2w"] >= R2_MIN
    t2 = Q0_BAND[0] <= fit["q0_ms"] <= Q0_BAND[1]
    t3 = abs(fit["c"]) <= C_MAX
    return dict(T1=bool(t1), T2=bool(t2), T3=bool(t3), PASS=bool(t1 and t2 and t3))


def power(sd_run, w_ms, n_sim=4000, seed=SEED, reps=REPS):
    """sd_run: SD α một run cho từng ô độ rộng. Các giả thuyết:
      H1   q0 = 0,565 ms, c = 0, lệch mô hình từng ô ε_j ~ N(0; 0,04) nhân vào q0 (khoảng 542–594 µs của K1);
      H1b  q0 = 0,629 ms, c = −0,0018 (khớp trực tiếp 3 ô κ≈1 của K1), ε_j ~ N(0; 0,04);
      H1n  q0 = 0,565 ms, c = 0, không lệch mô hình (danh định);
      H0   lệch hằng c = 0,0175, δ_j ~ N(0; 0,002) từng ô;
      H0w  lệch hằng c = 0,0175, δ_j ~ N(0; 0,005) từng ô (cấu trúc lớn, không theo 1/w)."""
    rng = np.random.default_rng(seed)
    w = np.asarray(w_ms, float)
    sd = np.asarray(sd_run, float)
    hyp = dict(H1=(0.565, 0.0, 0.04, None), H1b=(0.629, -0.0018, 0.04, None), H1n=(0.565, 0.0, 0.0, None),
               H0=(0.0, 0.0175, 0.0, 0.002), H0w=(0.0, 0.0175, 0.0, 0.005))
    out = {}
    for name, (q0, c, eps, dlt) in hyp.items():
        cnt = dict(T1=0, T2=0, T3=0, PASS=0)
        for _ in range(n_sim):
            mu = q0 * (1 + rng.normal(0, eps, w.size)) / w + c if eps else q0 / w + c
            if dlt:
                mu = mu + rng.normal(0, dlt, w.size)
            x = mu[:, None] + rng.normal(0, 1, (w.size, reps)) * sd[:, None]
            m = x.mean(1)
            se = x.std(1, ddof=1) / math.sqrt(reps)
            cr = criteria(fit_models(w, m, se))
            for k in cnt:
                cnt[k] += cr[k]
        out[name] = {k: v / n_sim for k, v in cnt.items()}
    return out
