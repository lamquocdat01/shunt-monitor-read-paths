#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_k1.py — Đề tài 22, phân tích K1 theo PREREG prereg-k1-v1. Không đổi sau khi băm.

  * Run hợp lệ: k1_lib.classify_cell_k1 (§10 PREREG E1; POR = cfg đọc lại ≠ cfg của khối; I_plat lệch > 3 % trung vị ô);
    mỗi ô dùng tối đa 30 run hợp lệ đầu tiên. Ô thiếu 30 run hợp lệ tính là TRƯỢT (T2) / T1 không đạt.
  * α quan sát = alpha_I_m3 của host (Model 2 M3, mọi cửa sổ trọng số T_r).
  * κ̂ của cấu hình: k1_lib.kappa_from_tr(T_r đo đầu phiên, P2/k1/tr/tr_all.json).
  * V_i = Var_θ α(θ) trên cửa sổ thật của run i (nhãn CNVR làm trơn, T_r của run, T_c = κ̂ T_r, xung chữ nhật, 1024 θ).
    u_norm,i từ chính plateau của run (k1_lib.u_norm_run). SD_pred² = trung bình_i V_i + SD_noise² + trung bình_i u_norm,i².
  * Khoảng T2 (thủ tục ghi trước, KHÔNG dùng α): MC trên hình học thật của 30 run, κ đều trên κ̂ ± √3 u_κ (7 mức, chung
    mỗi lượt), θ đều (512), nhiễu Gauss √(SD_noise² + ū_norm²); 2000 lượt, seed; phân vị 2,5 / 97,5 % của SD_sim/SD_pred,sim.
  * T2: các ô in_T2 = True trong P2/K1_GRID.csv (khoá trước run đầu); đạt khi số ô trượt ≤ k_allow_T2 (k1_bands.json).
  * T1: R = SD_obs(k1_3FFF_L) / SD_obs(k1_387F_L); đạt khi cận dưới bootstrap percentile 95 % (2000 lượt, resample run
    trong từng ô, seed) > 10 và cả hai ô đủ 30 run.
  * Kết cục: ĐẠT khi T1 và T2 cùng đạt; ngược lại KHÔNG ĐẠT. Phụ (không thuộc tiêu chí): ô κ ≈ 1 M, U.
Ghi P2/numbers_k1.json, P2/fig_k1_sdK.png.
Usage: python code/analyze_k1.py [--dir P2/k1 --grid P2/K1_GRID.csv --numbers P2/numbers_k1.json --fig P2/fig_k1_sdK.png]"""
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
sys.path.insert(0, str(HERE / "k1"))
sys.path.insert(0, str(HERE / "p2c"))
import k1_lib as KL  # noqa: E402
import p2c_lib as PL  # noqa: E402

REPS = 30


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="P2/k1")
    ap.add_argument("--grid", default="P2/K1_GRID.csv")
    ap.add_argument("--numbers", default="P2/numbers_k1.json")
    ap.add_argument("--fig", default="P2/fig_k1_sdK.png")
    ap.add_argument("--seed", type=int, default=24)
    a = ap.parse_args()
    d = ROOT / a.dir
    rng = np.random.default_rng(a.seed)
    grid = list(csv.DictReader(open(ROOT / a.grid, encoding="utf-8")))
    bands = json.load(open(d / "k1_bands.json", encoding="utf-8"))
    tr = json.load(open(d / "tr" / "tr_all.json", encoding="utf-8"))
    kap = KL.kappa_from_tr({c: tr[c]["Tr_us"] for c in KL.CFGS})
    rows = list(csv.DictReader(open(d / "grid" / "runs.csv", encoding="utf-8")))
    res = dict(label="K1 — phân tích theo PREREG prereg-k1-v1 (đăng ký trước)", seed=a.seed,
               Tr={c: tr[c]["Tr_us"] for c in KL.CFGS}, kappa={c: list(v) for c, v in kap.items()},
               k_allow_T2=bands["k_allow_T2"], cells={}, excluded=[])
    alphas = {}
    for g in grid:
        pid, cfg = g["point_id"], g["cfg"]
        k, uk = kap[cfg]
        rr = sorted([r for r in rows if r["point_id"] == pid], key=lambda r: int(r["run"]))
        valid, exc = KL.classify_cell_k1(rr, cfg)
        res["excluded"] += [dict(point_id=pid, run=int(r["run"]), reasons=rs) for r, rs in exc]
        use = valid[:REPS]
        al = np.array([f(r["alpha_I_m3"]) for r in use])
        alphas[pid] = al
        V, U2, tabs, geo = [], [], [], []
        ks = k + math.sqrt(3) * uk * np.linspace(-1, 1, 7)
        for r in use:
            z = np.load(d / "grid" / "raw" / ("%s_r%02d.npz" % (pid, int(r["run"]))))
            R = PL.Run(r, z)
            st = R.t_fit
            V.append(float(np.var(KL.alpha_theta(st, k * R.Tr, R.Tr, R.t0, R.P, R.w, R.n, 1024))))
            un = KL.u_norm_run(R.t, R.I, R.t0, R.I_off, R.I_plat, R.Tr, f(r.get("n_in_plat")))
            U2.append(un ** 2 if un == un else 0.0)
            tabs.append(np.stack([KL.alpha_theta(st, kk * R.Tr, R.Tr, R.t0, R.P, R.w, R.n, 512) for kk in ks]))
            geo.append((R.Tr, R.P, R.w, R.n))
        Tr_m = float(np.median([x[0] for x in geo])) if geo else f(g["Tr_us"])
        P_m = float(np.median([x[1] for x in geo])) if geo else f(g["P_us"])
        w_m = float(np.median([x[2] for x in geo])) if geo else f(g["w_ms"]) * 1e3
        n_m = int(np.median([x[3] for x in geo])) if geo else int(g["n_pulses"])
        sdn = KL.sd_noise(n_m, P_m, w_m, Tr_m, k, KL.SIGMA_UV[cfg])
        un2 = float(np.mean(U2)) if U2 else 0.0
        sd_obs = float(np.std(al, ddof=1)) if al.size > 1 else float("nan")
        sd_pred = math.sqrt(float(np.mean(V)) + sdn ** 2 + un2) if V else float("nan")
        lo = hi = float("nan")
        if tabs:
            T = np.stack(tabs)                                  # (runs, 7, 512)
            nr = T.shape[0]
            Vn = T[:, 3, :].var(axis=1)
            pred_sim = math.sqrt(float(Vn.mean()) + sdn ** 2 + un2)
            ki = rng.integers(0, 7, 2000)
            ti = rng.integers(0, T.shape[2], (2000, nr))
            sim = T[np.arange(nr)[None, :], ki[:, None], ti] + rng.normal(0, math.sqrt(sdn ** 2 + un2), (2000, nr))
            q = sim.std(axis=1, ddof=1) / pred_sim
            lo, hi = float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))
        complete = al.size >= REPS
        ratio = sd_obs / sd_pred if sd_pred > 0 else float("nan")
        in_t2 = g["in_T2"] == "True"
        res["cells"][pid] = dict(cfg=cfg, klass=g["klass"], kappa=k, n_valid=len(valid), n_attempts=len(rr), complete=complete,
                                 sd_obs=sd_obs, sd_pred=sd_pred, sd_M2=math.sqrt(float(np.mean(V))) if V else float("nan"),
                                 sd_noise=sdn, u_norm_rms=math.sqrt(un2), ratio=ratio, lo=lo, hi=hi, in_T2=in_t2,
                                 pass_T2=bool(complete and lo <= ratio <= hi) if in_t2 else None,
                                 sd_indep_grid=f(g["sd_indep"]), sd_flat_grid=f(g["sd_flat"]), K_grid=f(g["K"]),
                                 mean_alpha=float(al.mean()) if al.size else float("nan"))
    t2 = [p for p, c in res["cells"].items() if c["in_T2"]]
    fails = [p for p in t2 if not res["cells"][p]["pass_T2"]]
    res["T2"] = dict(cells=t2, fails=fails, n_fail=len(fails), k_allow=bands["k_allow_T2"], pass_=len(fails) <= bands["k_allow_T2"])
    num = [g["point_id"] for g in grid if g["T1_role"] == "num"][0]
    den = [g["point_id"] for g in grid if g["T1_role"] == "den"][0]
    an, ad = alphas[num], alphas[den]
    cn, cd = res["cells"][num], res["cells"][den]
    R = cn["sd_obs"] / cd["sd_obs"] if cd["sd_obs"] > 0 else float("nan")
    bs = []
    if an.size > 1 and ad.size > 1:
        for _ in range(2000):
            bn = an[rng.integers(0, an.size, an.size)].std(ddof=1)
            bd = ad[rng.integers(0, ad.size, ad.size)].std(ddof=1)
            bs.append(bn / bd if bd > 0 else float("inf"))
    ci = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))] if bs else [float("nan")] * 2
    t1ok = bool(cn["complete"] and cd["complete"] and ci[0] > 10.0)
    res["T1"] = dict(num=num, den=den, R=R, ci95_boot=ci, threshold=10.0, R_pred=cn["sd_pred"] / cd["sd_pred"], pass_=t1ok)
    res["outcome"] = "ĐẠT" if (t1ok and res["T2"]["pass_"]) else "KHÔNG ĐẠT"
    res["secondary_kappa1"] = {p: dict(sd_obs=c["sd_obs"], sd_pred=c["sd_pred"], below_floor=bool(c["sd_obs"] < KL.FLOOR),
                                       ratio_to_kappa05=(res["cells"]["k1_3FFF_" + c["klass"]]["sd_obs"] / c["sd_obs"]) if c["sd_obs"] > 0 else None)
                               for p, c in res["cells"].items() if c["cfg"] == "0x387F"}
    json.dump(res, open(ROOT / a.numbers, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("KẾT CỤC K1: %s" % res["outcome"])
    print("T1: R = %.2f, CI95 [%.2f; %.2f] (cận dưới > 10?) dự đoán %.1f ⇒ %s" % (R, ci[0], ci[1], res["T1"]["R_pred"], t1ok))
    for p, c in res["cells"].items():
        print("%-11s κ=%.4f n=%2d SD_obs=%.5f SD_pred=%.5f tỉ số=%.3f [%.3f; %.3f] %s" % (
            p, c["kappa"], c["n_valid"], c["sd_obs"], c["sd_pred"], c["ratio"], c["lo"], c["hi"],
            ("ĐẠT" if c["pass_T2"] else "TRƯỢT") if c["in_T2"] else "(phụ)"))
    print("T2: trượt %d ≤ %d ⇒ %s; run loại %d" % (len(fails), bands["k_allow_T2"], res["T2"]["pass_"], len(res["excluded"])))
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7.2, 5.0))
        col = {"0x3FEF": "#1f77b4", "0x3FFF": "#2ca02c", "0x387F": "#9467bd"}
        Ks = np.linspace(0, 3, 61)
        for cfg in KL.CFGS:
            k, _ = kap[cfg]
            gL = [g for g in grid if g["cfg"] == cfg and g["klass"] == "L"][0]
            Tr, w, n = f(gL["Tr_us"]), f(gL["w_ms"]) * 1e3, int(gL["n_pulses"])
            sdn = KL.sd_noise(n, 4 * Tr, w, Tr, k, KL.SIGMA_UV[cfg])
            ys = []
            for K in Ks:
                N = ((n - 1) * 4 * Tr + w) / Tr
                P = 4 * Tr / (1 + K / N)
                ys.append(math.sqrt(KL.var_ideal(Tr, k, P, w, n, 512) + sdn ** 2))
            ax.plot(Ks, ys, "-", color=col[cfg], lw=1, label="dự đoán κ = %.3f (w = 0,7 T_r)" % k)
            for kl, xk in (("L", 0.0), ("M", 0.5), ("U", 3.4)):
                c = res["cells"]["k1_%s_%s" % (cfg[2:], kl)]
                ax.plot([xk], [c["sd_obs"]], "o", color=col[cfg], ms=6, mfc="none" if not c["in_T2"] else col[cfg])
                ax.plot([xk], [c["sd_pred"]], "x", color=col[cfg], ms=6)
        ax.axhline(KL.FLOOR, color="0.5", ls=":", lw=0.8)
        ax.set_yscale("log")
        ax.set_xticks([0, 0.5, 1, 2, 3, 3.4])
        ax.set_xticklabels(["0 (L)", "0,5 (M)", "1", "2", "3", "U\n(K≥7, w=0,3 T_r)"])
        ax.set_xlabel("số phách K")
        ax.set_ylabel("SD(α)  (o = đo, x = dự đoán; o rỗng = ngoài T2)")
        ax.set_title("K1: %s — T1 R = %.0f [%.0f; %.0f]; T2 trượt %d/%d" % (res["outcome"], R, ci[0], ci[1], len(fails), len(t2)), fontsize=9)
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(ROOT / a.fig, dpi=150)
    except Exception as e:  # noqa: BLE001
        print("hình lỗi:", e)


if __name__ == "__main__":
    main()
