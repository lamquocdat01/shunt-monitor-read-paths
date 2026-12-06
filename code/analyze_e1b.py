#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_e1b.py — Đề tài 22, phân tích mini-E1b theo PREREG prereg-e1b-mini-v1 (CP2c2 QĐ 3). Không đổi sau khi băm.

  * Run hợp lệ: luật loại §10 của PREREG E1 (e1_campaign.classify_cell); mỗi ô dùng tối đa 30 run hợp lệ đầu tiên.
  * T2 (từng ô): SD_obs = SD mẫu (ddof 1) của alpha_I_m3; SD_pred² = trung bình_i V_M2,h,i + SD_noise² + u_norm²,
    V_M2,h,i = Var_θ r(θ; h) trên cửa sổ thật của run i (nhãn CNVR làm trơn, T_r của run, κ = 0,5), h từ floor_params.
    Ô đạt khi đủ 30 run hợp lệ VÀ SD_obs/SD_pred ∈ [lo, hi] (khoảng MC trong P2/E1B_MINI_GRID.csv). Toàn lưới đạt khi số ô trượt ≤ k.
  * T1: R = SD_obs(x = 2, P = 4T_r) / SD_obs(x = 2, P = 4,5T_r). Đạt khi R ∈ khoảng MC (mini_bands.json T1.band) VÀ
    cận dưới khoảng bootstrap 95 % (percentile, 2000 lượt, resample run độc lập trong từng ô, seed) > 1.
  * Kết cục: ĐẠT khi T1 và T2 cùng đạt; ngược lại KHÔNG ĐẠT.
Ghi P2/numbers_e1b.json, hình P2/fig_e1b_sd.png, P2/fig_e1b_x2_PTr.png.
Usage: python code/analyze_e1b.py --out P2/e1b --grid P2/E1B_MINI_GRID.csv --seed 23"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "e1b"))
sys.path.insert(0, str(HERE / "p2c"))
import e1_campaign as EC  # noqa: E402
import model_shape as M  # noqa: E402
import p2c_lib as PL  # noqa: E402

REPS = 30


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="P2/e1b")
    ap.add_argument("--grid", default="P2/E1B_MINI_GRID.csv")
    ap.add_argument("--numbers", default="P2/numbers_e1b.json")
    ap.add_argument("--figdir", default="P2")
    ap.add_argument("--seed", type=int, default=23)
    ap.add_argument("--n-boot", type=int, default=2000)
    a = ap.parse_args()
    out = ROOT / a.out
    rng = np.random.default_rng(a.seed)
    fp = json.load(open(out / "floor_params.json", encoding="utf-8"))
    bands = json.load(open(out / "mini_bands.json", encoding="utf-8"))
    grid = list(csv.DictReader(open(ROOT / a.grid, encoding="utf-8")))
    rows = list(csv.DictReader(open(out / "grid" / "runs.csv", encoding="utf-8")))
    A, TAU, UN = fp["a"], fp["tau_us"], fp["u_norm"]
    k_allowed = bands["k"]
    res = dict(label="mini-E1b — phân tích theo PREREG prereg-e1b-mini-v1 (đăng ký trước)", seed=a.seed,
               floor_params=dict(a=A, tau_us=TAU, u_norm=UN, kappa_hat=fp["kappa_hat"], L=fp["L"], valid=fp["valid"],
                                 ci95=fp["fits"][fp["main"]]["ci95"], cross=dict(a=fp["fits"][fp["cross"]]["a"], tau_us=fp["fits"][fp["cross"]]["tau_us"]),
                                 p2c=fp["p2c_reference"]), k=k_allowed, cells={}, excluded=[])
    alphas = {}
    for g in grid:
        pid = g["point_id"]
        rr = [r for r in rows if r["point_id"] == pid]
        valid, exc = EC.classify_cell(rr)
        res["excluded"] += [dict(point_id=pid, run=int(r["run"]), reasons=rs) for r, rs in exc]
        use = valid[:REPS]
        al = np.array([f(r["alpha_I_m3"]) for r in use])
        vp = []
        for r in use:
            z = np.load(out / "grid" / "raw" / ("%s_r%02d.npz" % (pid, int(r["run"]))))
            R = PL.Run(r, z)
            st = R.t_fit[R.sel] - R.Tr
            vp.append(M.var_m2h(st, R.t0, R.P, R.w, R.n, 0.5 * R.Tr, R.Tr, A, TAU, 1024))
        sdn = f(g["sd_noise"])
        sd_obs = float(np.std(al, ddof=1)) if al.size > 1 else float("nan")
        sd_pred = math.sqrt(float(np.mean(vp)) + sdn ** 2 + UN ** 2) if vp else float("nan")
        lo, hi = f(g["lo"]), f(g["hi"])
        ratio = sd_obs / sd_pred
        alphas[pid] = al
        res["cells"][pid] = dict(role=g["role"], n_valid=int(al.size), n_attempts=len(rr), n_excluded=len(exc), sd_obs=sd_obs,
                                 sd_pred=sd_pred, sd_M2h_runs=math.sqrt(float(np.mean(vp))) if vp else None, sd_noise=sdn, u_norm=UN,
                                 ratio=ratio, lo=lo, hi=hi, pass_T2=bool(al.size >= REPS and lo <= ratio <= hi), mean_alpha=float(np.mean(al)) if al.size else None,
                                 sd_pred_grid=f(g["sd_pred"]), sd_pred_const=f(g["sd_pred_const"]), sd_pred_rect=f(g["sd_pred_rect"]),
                                 ratio_vs_const=sd_obs / f(g["sd_pred_const"]), ratio_vs_rect=sd_obs / f(g["sd_pred_rect"]),
                                 x=f(g["x"]), P_over_Tr=f(g["P_over_Tr"]), complete=bool(al.size >= REPS))
    fails = [p for p, c in res["cells"].items() if not c["pass_T2"]]
    res["T2"] = dict(n_fail=len(fails), fails=fails, k=k_allowed, pass_=bool(len(fails) <= k_allowed),
                     all_complete=all(c["complete"] for c in res["cells"].values()))
    num, den = bands["T1"]["num"], bands["T1"]["den"]
    x, y = alphas[num], alphas[den]
    R = float(np.std(x, ddof=1) / np.std(y, ddof=1))
    i = rng.integers(0, len(x), (a.n_boot, len(x)))
    j = rng.integers(0, len(y), (a.n_boot, len(y)))
    rb = np.std(x[i], axis=1, ddof=1) / np.std(y[j], axis=1, ddof=1)
    ci = [float(np.quantile(rb, 0.025)), float(np.quantile(rb, 0.975))]
    band = bands["T1"]["band"]
    res["T1"] = dict(num=num, den=den, ratio=R, ci95_boot=ci, band=band, pred=bands["T1"]["pred"],
                     in_band=bool(band[0] <= R <= band[1]), excludes_1=bool(ci[0] > 1.0))
    res["T1"]["pass_"] = bool(res["T1"]["in_band"] and res["T1"]["excludes_1"] and len(x) >= REPS and len(y) >= REPS)
    res["outcome"] = "ĐẠT" if (res["T1"]["pass_"] and res["T2"]["pass_"]) else "KHÔNG ĐẠT"
    res["power_prereg"] = bands["power"]
    Path(ROOT / a.numbers).write_text(json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")

    # ── hình ──
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5.6, 5))
    for p, c in res["cells"].items():
        col = "#1f6feb" if c["pass_T2"] else "#d1242f"
        ax.errorbar(c["sd_pred"], c["sd_obs"], yerr=[[c["sd_obs"] - c["lo"] * c["sd_pred"] if c["sd_obs"] > c["lo"] * c["sd_pred"] else 0],
                    [max(c["hi"] * c["sd_pred"] - c["sd_obs"], 0)]], fmt="o", color=col, ms=5, capsize=2, alpha=0.9)
        ax.annotate(p.replace("b_", ""), (c["sd_pred"], c["sd_obs"]), fontsize=6, xytext=(4, -8), textcoords="offset points")
    lim = [5e-4, 1.0]
    ax.plot(lim, lim, "k-", lw=0.7)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("SD_pred (Model 2 + dạng xung + u_norm)"); ax.set_ylabel("SD_obs")
    ax.set_title("mini-E1b: %s (T2 trượt %d/%d, k = %d)" % (res["outcome"], len(fails), len(res["cells"]), k_allowed), fontsize=9)
    fig.tight_layout(); fig.savefig(ROOT / a.figdir / "fig_e1b_sd.png", dpi=150); plt.close(fig)

    Tr = bands["Tr_us"]
    ptr = np.round(np.arange(3.9, 10.11, 0.01), 3)
    curves = dict(shape=[], const=[], rect=[])
    cc = bands["c_const"]
    for q in ptr:
        P = q * Tr; w = Tr; n = int(round(60e6 / P))
        st = M.nominal_starts(P, w, n, Tr)
        vs = M.var_m2h(st, 0.0, P, w, n, Tr / 2, Tr, A, TAU, 512)
        vr = M.var_m2h(st, 0.0, P, w, n, Tr / 2, Tr, 0.0, 1.0, 512)
        sn = M.sd_noise(n, P, w, Tr)
        curves["shape"].append(math.sqrt(vs + sn ** 2 + UN ** 2)); curves["const"].append(math.sqrt(vr + sn ** 2 + cc ** 2))
        curves["rect"].append(math.sqrt(vr + sn ** 2))
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.plot(ptr, curves["shape"], color="#1f6feb", lw=1, label="Model 2 + dạng xung (CHAR) + u_norm")
    ax.plot(ptr, curves["const"], color="#9a6700", lw=1, ls="--", label="nền hằng số (P2C)")
    ax.plot(ptr, curves["rect"], color="#6e7781", lw=1, ls=":", label="xung chữ nhật (E1)")
    for p, c in res["cells"].items():
        if abs(c["x"] - 2) < 0.01:
            xb = alphas[p]
            bb = np.std(xb[rng.integers(0, len(xb), (a.n_boot, len(xb)))], axis=1, ddof=1)
            ax.errorbar(c["P_over_Tr"], c["sd_obs"], yerr=[[c["sd_obs"] - np.quantile(bb, 0.025)], [np.quantile(bb, 0.975) - c["sd_obs"]]],
                        fmt="s", color="k", ms=5, capsize=3)
    ax.set_yscale("log"); ax.set_xlabel("P / T_r  (x = 2, w = T_r)"); ax.set_ylabel("SD(α)"); ax.legend(fontsize=7)
    ax.set_title("mini-E1b T1: R = %.2f [%.2f; %.2f], khoảng MC [%.2f; %.2f]" % (R, ci[0], ci[1], band[0], band[1]), fontsize=9)
    fig.tight_layout(); fig.savefig(ROOT / a.figdir / "fig_e1b_x2_PTr.png", dpi=150); plt.close(fig)

    print("KẾT CỤC mini-E1b: %s" % res["outcome"])
    print("T1: R = %.3f, CI95 [%.3f; %.3f], khoảng MC [%.3f; %.3f] ⇒ %s" % (R, ci[0], ci[1], band[0], band[1], res["T1"]["pass_"]))
    for p, c in res["cells"].items():
        print("%-28s n=%2d SD_obs=%.6f SD_pred=%.6f ratio=%.3f [%.3f; %.3f] %s" % (p, c["n_valid"], c["sd_obs"], c["sd_pred"], c["ratio"],
              c["lo"], c["hi"], "ĐẠT" if c["pass_T2"] else "TRƯỢT"))
    print("T2: trượt %d ≤ k = %d ⇒ %s; run loại %d" % (len(fails), k_allowed, res["T2"]["pass_"], len(res["excluded"])))
    return 0


if __name__ == "__main__":
    sys.exit(main())
