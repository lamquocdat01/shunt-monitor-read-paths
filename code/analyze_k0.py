#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_k0.py — Đề tài 22, phân tích K0 theo PREREG prereg-k0-v1. Không đổi sau khi băm.

  * Mỗi run trong P2/k0/pred_runs.csv (đã qua luật loại, tối đa 30 / ô) và mỗi T_poll ∈ {155, 500, 1000} ms:
    α_poll = k0_lib.alpha_poll_observed(run, T_poll, ψ) với ψ ghi sẵn trong pred_runs.csv (luật seed 25).
  * Mỗi tổ hợp (ô, T_poll) có included = True trong P2/K0_CELLS.csv:
    SD_obs = SD mẫu (ddof 1) của α_poll; tỉ số = SD_obs / sd_pred; trong khoảng khi lo ≤ tỉ số ≤ hi.
  * Tiêu chí: (a) tỉ lệ tổ hợp trong khoảng ≥ 0,90; (b) độ dốc OLS của ln SD_obs theo ln sd_pred trên mọi tổ hợp
    included ∈ [0,9; 1,1]. K0 ĐẠT khi (a) và (b) cùng đạt; ngược lại KHÔNG ĐẠT.
  * Mô tả thêm (không thuộc tiêu chí): bootstrap 95 % của độ dốc (2000 lượt, seed), số theo T_poll, trung bình α_poll.
  * --synthetic: thay dòng đo bằng dòng tổng hợp theo mô hình (kiểm script trước khi băm); ghi vào P2/k0/synthetic/.
Ghi P2/numbers_k0.json, P2/k0/alpha_poll_runs.csv, P2/fig_k0_sd.png.
Usage: python code/analyze_k0.py [--synthetic]"""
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
sys.path.insert(0, str(HERE / "k0"))
sys.path.insert(0, str(HERE / "p2c"))
import k0_lib as K  # noqa: E402
import p2c_lib as PL  # noqa: E402

DATASETS = {"e1": ("P2/e1/runs.csv", "P2/e1/raw"), "e1b": ("P2/e1b/grid/runs.csv", "P2/e1b/grid/raw")}
FRAC_MIN, SLOPE_LO, SLOPE_HI = 0.90, 0.9, 1.1


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def ols_slope(x, y):
    x, y = np.asarray(x), np.asarray(y)
    xm, ym = x.mean(), y.mean()
    return float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum())


def synth_current(R, rng):
    """Dòng tổng hợp theo mô hình (chữ nhật, κ = 0,5, pha θ ngẫu nhiên) + nhiễu chuyển đổi 0,0289 mA."""
    starts = R.t_fit - R.Tr + rng.uniform(0, R.Tr)
    Tc = 0.5 * R.Tr
    O = K.S_rect(starts + Tc, R.t0, R.P, R.w, R.n) - K.S_rect(starts, R.t0, R.P, R.w, R.n)
    return R.I_off + (R.I_plat - R.I_off) * O / Tc + rng.normal(0.0, 0.0289, O.size)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--seed", type=int, default=26)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    outdir = ROOT / ("P2/k0/synthetic" if a.synthetic else "P2/k0")
    outdir.mkdir(parents=True, exist_ok=True)
    num_path = outdir / "numbers_k0_synthetic.json" if a.synthetic else ROOT / "P2/numbers_k0.json"
    fig_path = outdir / "fig_k0_sd_synthetic.png" if a.synthetic else ROOT / "P2/fig_k0_sd.png"
    pred = list(csv.DictReader(open(ROOT / "P2/k0/pred_runs.csv", encoding="utf-8")))
    cells = list(csv.DictReader(open(ROOT / "P2/K0_CELLS.csv", encoding="utf-8")))
    rows = {ds: {(r["point_id"], int(r["run"])): r for r in csv.DictReader(open(ROOT / rc, encoding="utf-8"))}
            for ds, (rc, _) in DATASETS.items()}
    srng = np.random.default_rng(99)
    al = {}
    out_runs = []
    for p in pred:
        ds, pid, run = p["dataset"], p["point_id"], int(p["run"])
        z = np.load(ROOT / DATASETS[ds][1] / ("%s_r%02d.npz" % (pid, run)))
        R = PL.Run(rows[ds][(pid, run)], z)
        if a.synthetic:
            R.I = synth_current(R, srng)
        rec = dict(dataset=ds, point_id=pid, run=run)
        for Tp in K.TPOLLS_US:
            tag = int(Tp / 1000)
            alpha, nk = K.alpha_poll_observed(R, Tp, f(p["psi_%d" % tag]))
            al.setdefault((ds, pid, tag), []).append(alpha)
            rec["alpha_%d" % tag] = alpha
            rec["n_kept_%d" % tag] = nk
        out_runs.append(rec)
    with open(outdir / "alpha_poll_runs.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(out_runs[0].keys()))
        wr.writeheader()
        wr.writerows(out_runs)
    res = dict(label=("K0 — KIỂM SCRIPT trên dòng TỔNG HỢP (không phải kết quả)" if a.synthetic else
                      "K0 — phân tích theo PREREG prereg-k0-v1 (đăng ký trước hồi cứu)"),
               criteria=dict(frac_min=FRAC_MIN, slope=[SLOPE_LO, SLOPE_HI]), combos=[])
    xs, ys = [], []
    for c in cells:
        if c["included"] != "True":
            continue
        key = (c["dataset"], c["point_id"], int(c["Tpoll_ms"]))
        v = np.array(al[key])
        sd_obs = float(np.std(v, ddof=1))
        sdp, lo, hi = f(c["sd_pred"]), f(c["lo"]), f(c["hi"])
        ratio = sd_obs / sdp
        res["combos"].append(dict(dataset=key[0], point_id=key[1], Tpoll_ms=key[2], n=int(v.size), sd_obs=sd_obs, sd_pred=sdp,
                                  sd_full=f(c["sd_full"]), ratio=ratio, lo=lo, hi=hi, in_band=bool(lo <= ratio <= hi),
                                  mean_alpha=float(v.mean())))
        xs.append(math.log(sdp))
        ys.append(math.log(sd_obs))
    cb = res["combos"]
    n_in = sum(c["in_band"] for c in cb)
    frac = n_in / len(cb)
    slope = ols_slope(xs, ys)
    xs, ys = np.array(xs), np.array(ys)
    bs = []
    for _ in range(2000):
        i = rng.integers(0, xs.size, xs.size)
        bs.append(ols_slope(xs[i], ys[i]))
    res["n_combos"] = len(cb)
    res["n_in_band"] = n_in
    res["frac_in_band"] = frac
    res["slope"] = slope
    res["slope_boot95"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
    res["by_Tpoll"] = {str(t): dict(n=sum(1 for c in cb if c["Tpoll_ms"] == t), n_in=sum(1 for c in cb if c["Tpoll_ms"] == t and c["in_band"]),
                                    slope=ols_slope([math.log(c["sd_pred"]) for c in cb if c["Tpoll_ms"] == t],
                                                    [math.log(c["sd_obs"]) for c in cb if c["Tpoll_ms"] == t]))
                       for t in (155, 500, 1000)}
    res["pass_frac"] = bool(frac >= FRAC_MIN)
    res["pass_slope"] = bool(SLOPE_LO <= slope <= SLOPE_HI)
    res["outcome"] = "ĐẠT" if (res["pass_frac"] and res["pass_slope"]) else "KHÔNG ĐẠT"
    res["out_of_band"] = [dict(point_id=c["point_id"], Tpoll_ms=c["Tpoll_ms"], ratio=c["ratio"], lo=c["lo"], hi=c["hi"], sd_pred=c["sd_pred"])
                          for c in cb if not c["in_band"]]
    json.dump(res, open(num_path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("KẾT CỤC K0%s: %s" % (" (TỔNG HỢP)" if a.synthetic else "", res["outcome"]))
    print("trong khoảng %d/%d = %.3f (≥ %.2f) ; độ dốc %.4f [%0.4f; %0.4f] (∈ [%.1f; %.1f])" % (
        n_in, len(cb), frac, FRAC_MIN, slope, *res["slope_boot95"], SLOPE_LO, SLOPE_HI))
    for t, v in res["by_Tpoll"].items():
        print("  T_poll %s ms: %d/%d trong khoảng, độ dốc %.3f" % (t, v["n_in"], v["n"], v["slope"]))
    for o in res["out_of_band"]:
        print("  ngoài khoảng:", o)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(6.2, 5.6))
        mk = {155: ("o", "#1f77b4"), 500: ("s", "#2ca02c"), 1000: ("^", "#9467bd")}
        for t in (155, 500, 1000):
            cc = [c for c in cb if c["Tpoll_ms"] == t]
            ax.scatter([c["sd_pred"] for c in cc], [c["sd_obs"] for c in cc], marker=mk[t][0], s=22,
                       facecolors="none", edgecolors=mk[t][1], label="T_poll = %d ms" % t)
            bad = [c for c in cc if not c["in_band"]]
            ax.scatter([c["sd_pred"] for c in bad], [c["sd_obs"] for c in bad], marker=mk[t][0], s=22, color="#d62728")
        v = [c["sd_pred"] for c in cb] + [c["sd_obs"] for c in cb]
        lim = [min(v) / 1.5, max(v) * 1.5]
        ax.plot(lim, lim, "k-", lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("SD_pred (Model 2 thưa hoá + nhiễu)")
        ax.set_ylabel("SD_obs (logger hỏi vòng giả lập)")
        ax.set_title("K0%s: %s — %d/%d trong khoảng, độ dốc %.3f" % (" TỔNG HỢP" if a.synthetic else "", res["outcome"], n_in, len(cb), slope),
                     fontsize=9)
        ax.legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(fig_path, dpi=150)
    except Exception as e:  # noqa: BLE001
        print("hình lỗi:", e)


if __name__ == "__main__":
    main()
