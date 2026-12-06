#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""NHÁP lưới E1b (chưa đóng băng; CP2b QĐ 3, P2C Việc 3). Dự đoán Model 2 với dạng xung đo được
I(t) = I_on(1 + a·e^{−t/τ}) (a, τ: tham số NHÁP lấy từ P2C E-b; E1b sẽ thay bằng phép đo đặc trưng riêng), κ = 0,5,
cộng u_norm² (H1, NHÁP từ P2C) và SD_noise² (lượng tử, công thức của make_e1_grid_final với số đo P2A).
Khoảng chấp nhận NHÁP: χ² df 29 quanh SD_pred (bản cuối phải dùng MC như make_e1_grid_final, vì α không Gauss).
Ghi P2/E1B_GRID_DRAFT.csv + P2/e1b_grid_draft_summary.json. Usage: python code/p2c/make_e1b_grid_draft.py --seed 23"""
import argparse
import csv
import json
import math
import random
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
TR = 133287.33          # µs (rig_char_22)
TC = TR / 2
TRAIN_US = 60e6
SIGMA_CONV_UV, R_SH, I_ON = 2.89, 0.100, 0.127
OFF_S = PLAT_S = 10.0
RUN_S = 83.0            # đo trong E1 (04–06-12): 27,4 h / 1170 run ≈ 84 s gồm cả measure-tr; 83 s/run


def S(x, n, P, w, shape):
    u = np.clip(np.asarray(x, float), 0.0, None)
    q = np.minimum(np.floor(u / P), n - 1)
    r = np.minimum(u - q * P, w)
    if shape is None:
        return q * w + r
    a, tau = shape
    return q * (w + a * tau * (1 - math.exp(-w / tau))) + r + a * tau * (1 - np.exp(-r / tau))


def alpha_theta(n, P, w, shape, n_theta=2048):
    span = (n - 1) * P + w
    k0 = math.floor(-TR / TR) - 1
    starts = np.arange(k0, int((span + 2 * TR) / TR) + 2) * TR - TR
    th = (np.arange(n_theta) + 0.5) / n_theta * TR
    tot = np.zeros(n_theta)
    for i0 in range(0, len(starts), 64):
        u = starts[i0:i0 + 64][None, :] + th[:, None]
        tot += np.sum(S(u + TC, n, P, w, shape) - S(u, n, P, w, shape), axis=1)
    # chọn như alpha_I_m3: mọi cửa sổ giao [−T_r, span + T_r] (cửa sổ ngoài đóng góp 0)
    return tot / (0.5 * n * w) - 1.0


def noise_sd(n, P, w):
    sr = SIGMA_CONV_UV * 1e-6 / (R_SH * I_ON)
    nW = int(((n - 1) * P + w + 2 * TR) / TR)
    n_off = int(OFF_S * 1e6 / TR)
    n_pl = int((PLAT_S * 1e6 - TC) / TR)
    g = TR / (n * w)
    return math.sqrt(sr ** 2 * (g ** 2 * nW + (1 - g * nW) ** 2 / n_off + 1.0 / n_pl))


def chi_band(R=30):
    return math.sqrt(stats.chi2.ppf(0.025, R - 1) / (R - 1)), math.sqrt(stats.chi2.ppf(0.975, R - 1) / (R - 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=23)
    ap.add_argument("--a", type=float, default=0.08)
    ap.add_argument("--tau-us", type=float, default=4500.0)
    ap.add_argument("--u-norm", type=float, default=0.00084)
    ap.add_argument("--p-cell", type=float, default=0.05)
    a = ap.parse_args()
    shape = (a.a, a.tau_us)
    e1 = {r["point_id"]: r for r in csv.DictReader(open(ROOT / "P2/E1_GRID_SHORT10.csv", encoding="utf-8"))}
    cells = []

    def from_e1(pid, role):
        r = e1[pid]
        w = float(r["w_ms"]) * 1e3; gap = float(r["gap_us"]); n = int(r["n_pulses"])
        cells.append(dict(point_id="b_" + pid, role=role, src="E1 " + pid, w_us=w, gap_us=gap, n=n))

    def new(pid, role, x, P_over_Tr=None, D=None, n=None):
        w = x * TC
        P = P_over_Tr * TR if P_over_Tr else w / D
        n = n or int(round(TRAIN_US / P))
        cells.append(dict(point_id="b_" + pid, role=role, src="mới", w_us=round(w, 1), gap_us=round(P - w, 1), n=n))

    # ── vùng nền (SD_pred chữ nhật < 0,0025): ≥ 10 ô ──
    for pid in ("main_x2.000_D25", "main_x2.000_D10", "null_x0.35_D05", "main_x0.200_D25", "main_x0.500_D10",
                "main_x1.500_D10", "null_x0.70_D10", "main_x3.000_D25"):
        from_e1(pid, "floor_repeat")
    new("x2.000_D05_P20", "floor_new: zero bền, xung vọt khoá pha (P = 20 T_r)", 2.0, P_over_Tr=20)
    new("x4.000_D25_P8", "floor_new: zero bền w = 2T_r, P = 8 T_r", 4.0, P_over_Tr=8)
    new("x2.000_D22_P4.5", "floor_new: zero bền, P = 4,5 T_r (xung vọt luân phiên pha ⇒ số hạng dạng nhỏ)", 2.0, P_over_Tr=4.5)
    new("x2.000_D19_P5.25", "floor_new: zero bền, P = 5,25 T_r", 2.0, P_over_Tr=5.25)
    new("x6.000_D25_P12", "floor_new: zero bền w = 3T_r", 6.0, P_over_Tr=12)
    # ── đối chứng vùng đã khớp ──
    for pid in ("main_x1.000_D05", "main_x1.000_D10", "main_x1.000_D25", "main_x0.500_D25", "kband_x0.50_D25_K0.25",
                "kband_x0.50_D25_K1.00", "kband_x1.00_D25_K0.50", "kband_x1.00_D25_K1.50", "multi_x1.00_D25_K7",
                "locked_x0.50_D25", "locked_x1.00_D25"):
        from_e1(pid, "control")
    # ── cặp n chẵn/lẻ ──
    for pid in ("null_x0.35_D05_pair_n127",):
        from_e1(pid, "pair_nodd")
    new("x2.000_D25_n113_pair", "pair: x = 2, P = 4 T_r, n lẻ 113 (n chẵn ở b_main_x2.000_D25 là 113 ⇒ dùng 112)", 2.0, P_over_Tr=4.0, n=112)
    # ── ba ô trượt lẻ lặp nguyên cấu hình ──
    for pid in ("main_x0.200_D10", "locked_x0.20_D10", "null_x0.70_D10_pair_n127"):
        from_e1(pid, "odd_repeat")

    lo, hi = chi_band(30)
    for c in cells:
        P = c["w_us"] + c["gap_us"]
        c["P_us"] = round(P, 1); c["D"] = round(c["w_us"] / P, 6); c["x"] = round(c["w_us"] / TC, 4); c["P_over_Tr"] = round(P / TR, 5)
        ar = alpha_theta(c["n"], P, c["w_us"], None); ash = alpha_theta(c["n"], P, c["w_us"], shape)
        c["sd_M2_rect"] = float(np.std(ar)); c["sd_M2_shape"] = float(np.std(ash)); c["bias_shape"] = float(np.mean(ash))
        c["sd_noise"] = noise_sd(c["n"], P, c["w_us"])
        c["sd_pred_E1model"] = math.sqrt(c["sd_M2_rect"] ** 2 + c["sd_noise"] ** 2)
        c["sd_pred_E1b"] = math.sqrt(c["sd_M2_shape"] ** 2 + c["sd_noise"] ** 2 + a.u_norm ** 2)
        c["floor_region"] = bool(c["sd_pred_E1model"] < 0.0025)
        c["lo_draft"], c["hi_draft"] = lo, hi
        # phân biệt: dự đoán E1b có nằm ngoài khoảng của mô hình E1 (chữ nhật, không nền) không
        c["discriminating_vs_E1model"] = bool(not (lo <= c["sd_pred_E1b"] / c["sd_pred_E1model"] <= hi))
    order = list(range(len(cells)))
    random.Random(a.seed).shuffle(order)
    for i, j in enumerate(order):
        cells[j]["order"] = i + 1
    keys = ["point_id", "role", "src", "order", "w_us", "gap_us", "P_us", "n", "D", "x", "P_over_Tr", "sd_M2_rect", "sd_M2_shape",
            "bias_shape", "sd_noise", "sd_pred_E1model", "sd_pred_E1b", "floor_region", "discriminating_vs_E1model", "lo_draft", "hi_draft"]
    with open(ROOT / "P2/E1B_GRID_DRAFT.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        for c in cells:
            w.writerow({k: (round(c[k], 7) if isinstance(c[k], float) else c[k]) for k in keys})
    N = len(cells)
    k_allowed = next(k for k in range(N) if stats.binom.sf(k, N, a.p_cell) <= 0.02)
    summ = dict(note="NHÁP — chưa đóng băng; tham số dạng xung và u_norm sẽ thay bằng phép đo đặc trưng (FLOOR_TERM_22.md)",
                seed=a.seed, a=a.a, tau_us=a.tau_us, u_norm=a.u_norm, n_cells=N,
                n_floor_region=sum(c["floor_region"] for c in cells), n_discriminating=sum(c["discriminating_vs_E1model"] for c in cells),
                p_cell=a.p_cell, k_allowed=int(k_allowed), p_false_fail=float(stats.binom.sf(k_allowed, N, a.p_cell)),
                runs=30, run_s=RUN_S, machine_hours=round(N * 30 * RUN_S / 3600, 2),
                with_char_and_tr_hours=round(N * 30 * RUN_S / 3600 + 0.5 + 1.0, 2))
    (ROOT / "P2/e1b_grid_draft_summary.json").write_text(json.dumps(summ, indent=1, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summ, indent=1, ensure_ascii=False))
    for c in cells:
        print("%-36s x=%.3f D=%.3f P/Tr=%.4f n=%d rect=%.5f shape=%.5f pred=%.5f %s" % (c["point_id"], c["x"], c["D"], c["P_over_Tr"], c["n"],
              c["sd_M2_rect"], c["sd_M2_shape"], c["sd_pred_E1b"], "FLOOR" if c["floor_region"] else ""))


if __name__ == "__main__":
    main()
