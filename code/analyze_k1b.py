#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_k1b.py — Đề tài 22, phân tích K1b theo PREREG prereg-k1b-v1. Không đổi sau khi băm.

  * Run hợp lệ: k1_lib.classify_cell_k1(rows, "0x387F") (luật loại K1); mỗi ô dùng 15 run hợp lệ đầu tiên (theo số run).
  * α = alpha_I_m3 của host. m_j = mean, se_j = SD(ddof 1)/√15.
  * Tiêu chí trên 5 ô độ rộng (k1b_lib.WIDTH_CELLS): fit WLS mô hình A (q0/w + c) và B (c); T1 ΔBIC ≥ 10 và R²_w ≥ 0,90;
    T2 q0 ∈ [0,45; 0,70] ms; T3 |c| ≤ 0,003. Ô độ rộng thiếu 15 run hợp lệ ⇒ KHÔNG ĐẠT. ĐẠT ⇔ T1 ∧ T2 ∧ T3.
  * Báo kèm (không thuộc tiêu chí): bootstrap 95 % của q0, c (2000 lượt, lấy lại run trong ô, seed 25);
    S1 khoảng nghỉ: q0_g = (m_g − c)·w cho G13S, W13, G13L; "phụ thuộc khoảng nghỉ" khi |m_G13S − m_G13L| > 3·SE_diff;
    S2 lặp K1: m(R387FU) − 0,029680 (mean α ô 387F_U của K1), z theo SE của K1b;
    S3 tích m_j·w_j từng ô;
    S4 I(t) trực tiếp (itrace, chỉ mô tả): dạng xung thời gian tương đương, I_off/I_plat = mean plateau 9 bit;
       nền cục bộ b = mean trong khoảng nghỉ [sườn xuống + 30 ms, sườn lên kế − 5 ms]; chia q_pre (5 ms trước sườn lên),
       q_rise (trong xung, so với I_plat), q_fall (30 ms sau sườn xuống); q_total = tổng ba phần; độ trễ tắt (50 %).
Ghi <dir>/numbers_k1b.json, <dir>/fig_k1b_alpha_invw.png, <dir>/fig_k1b_itrace.png.
Usage: python code/analyze_k1b.py [--dir P3/k1b --grid P3/k1b/K1B_GRID.csv]"""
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
sys.path.insert(0, str(HERE / "k1b"))
import k1_lib as KL  # noqa: E402
import k1b_lib as LB  # noqa: E402


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def cell_stats(rows, pid, reps):
    rr = sorted([r for r in rows if r["point_id"] == pid], key=lambda r: int(r["run"]))
    valid, exc = KL.classify_cell_k1(rr, LB.CFG) if rr else ([], [])
    v = valid[:reps]
    al = np.array([f(r["alpha_I_m3"]) for r in v])
    return dict(n_attempts=len(rr), n_valid=len(valid), n_used=int(al.size), excluded=[dict(run=r["run"], why=w) for r, w in exc],
                alpha=al.tolist(), mean=float(al.mean()) if al.size else float("nan"),
                sd=float(al.std(ddof=1)) if al.size > 1 else float("nan"),
                se=float(al.std(ddof=1) / math.sqrt(al.size)) if al.size > 1 else float("nan"),
                I_plat_med=float(np.median([f(r["I_plat_A"]) for r in v])) if v else float("nan"),
                Tr_med=float(np.median([f(r["Tr_us"]) for r in v])) if v else float("nan"))


def itrace(d):
    """S4 — mô tả. Trả dict theo độ rộng."""
    p = d / "itrace" / "itrace.json"
    if not p.exists():
        return dict(available=False)
    meta = json.load(open(p, encoding="utf-8"))
    res = dict(available=True, mode=meta.get("mode"), probe=meta.get("probe"), error=meta.get("error"), widths={})
    for wus in sorted({t["w_us"] for t in meta.get("trains", [])}):
        pl = np.load(d / "itrace" / ("plat_w%05d.npz" % (wus // 1000)))
        tp, Ip, t0p, t1p = pl["t_us"], pl["I_mA"], float(pl["t0_us"]), float(pl["t1_us"])
        I_off = float(np.mean(Ip[tp < t0p - 0.2e6]))                   # mean, không median: dữ liệu lượng tử thô
        I_plat = float(np.mean(Ip[(tp > t0p + 1.0e6) & (tp < t1p - 0.1e6)]))
        dI = I_plat - I_off
        ph_all, y_all, wm, Pm = [], [], [], []
        for tr in [t for t in meta["trains"] if t["w_us"] == wus]:
            z = np.load(d / "itrace" / (tr["tag"] + ".npz"))
            t, I, t0, P, n = z["t_us"], z["I_mA"], float(z["t0_us"]), float(z["P_us"]), int(z["n"])
            wm.append(float(z["sum_on_us"]) / n); Pm.append(P)
            u = t - t0
            k = np.floor(u / P)
            m = (k >= 0) & (k <= n - 1)
            ph_all.append(u[m] - k[m] * P); y_all.append((I[m] - I_off) / dI)
        ph, y = np.concatenate(ph_all), np.concatenate(y_all)
        P, w = float(np.median(Pm)), float(np.mean(wm))
        bw = 100.0 if wus <= 20000 else 250.0
        nb = int(math.ceil(P / bw))
        idx = np.minimum((ph / bw).astype(int), nb - 1)
        cnt = np.bincount(idx, minlength=nb)
        ym = np.bincount(idx, weights=y, minlength=nb) / np.maximum(cnt, 1)
        ok = cnt > 0
        xc = (np.arange(nb) + 0.5) * bw
        ym = np.interp(xc, xc[ok], ym[ok])
        above = np.where(ym >= 0.5)[0]
        i_r = int(above[0]) if above.size else 0
        x_r = xc[i_r - 1] + (0.5 - ym[i_r - 1]) / (ym[i_r] - ym[i_r - 1]) * bw if i_r > 0 else xc[0]
        after = np.where((xc > x_r + 0.5 * w) & (ym < 0.5))[0]
        i_f = int(after[0]) if after.size else nb - 1
        x_f = xc[i_f - 1] + (0.5 - ym[i_f - 1]) / (ym[i_f] - ym[i_f - 1]) * bw
        # nền cục bộ trong khoảng nghỉ (xa hai sườn) — tránh lệch I_off của plateau nhân với khoảng nghỉ dài
        gapm = (xc > x_f + 30000) & (xc < x_r + P - 5000)
        b = float(np.mean(ym[gapm])) if gapm.sum() >= 5 else 0.0
        yc = (ym - b) / (1.0 - b)
        pre = (xc >= x_r - 5000) & (xc < x_r)
        ins = (xc >= x_r) & (xc < x_r + w)
        post = (xc >= x_r + w) & (xc < x_r + w + 30000)
        q_pre, q_rise, q_fall = (float(np.sum(yc[pre]) * bw / 1e3), float(np.sum(yc[ins] - 1.0) * bw / 1e3), float(np.sum(yc[post]) * bw / 1e3))
        res["widths"][str(wus)] = dict(
            n_trains=len(wm), n_samples=int(y.size), bin_us=bw, P_us=P, w_meas_us=w, I_off_mA=I_off, I_plat_mA=I_plat, gap_baseline=b,
            raw_quantum_mA=float(np.min(np.diff(np.unique(np.round(Ip, 4))))) if np.unique(Ip).size > 1 else None,
            q_total_ms=q_pre + q_rise + q_fall, q_pre_ms=q_pre, q_rise_ms=q_rise, q_fall_ms=q_fall,
            x_rise50_us=float(x_r), x_fall50_us=float(x_f),
            off_delay_us=float(x_f - x_r - w), peak_rel=float(yc[ins].max()) if ins.any() else float("nan"),
            profile_x_us=xc[: int(min(nb, (x_r + w + 15000) / bw))].round(1).tolist(),
            profile_y=yc[: int(min(nb, (x_r + w + 15000) / bw))].round(5).tolist())
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="P3/k1b")
    ap.add_argument("--grid", default="P3/k1b/K1B_GRID.csv")
    ap.add_argument("--reps", type=int, default=LB.REPS)
    ap.add_argument("--seed", type=int, default=LB.SEED)
    a = ap.parse_args()
    d = ROOT / a.dir
    rng = np.random.default_rng(a.seed)
    grid = list(csv.DictReader(open(ROOT / a.grid, encoding="utf-8")))
    rows = list(csv.DictReader(open(d / "grid" / "runs.csv", encoding="utf-8")))
    cells = {g["point_id"]: dict(cell_stats(rows, g["point_id"], a.reps), w_ms=f(g["w_ms"]), gap_us=f(g["gap_us"]), role=g["role"])
             for g in grid}
    wc = list(LB.WIDTH_CELLS)
    complete = all(cells[p]["n_used"] >= a.reps for p in wc)
    w = np.array([cells[p]["w_ms"] for p in wc])
    m = np.array([cells[p]["mean"] for p in wc])
    se = np.array([cells[p]["se"] for p in wc])
    fit = LB.fit_models(w, m, se)
    cr = LB.criteria(fit)
    if not complete:
        cr = dict(cr, PASS=False, note="ô độ rộng thiếu %d run hợp lệ" % a.reps)
    # bootstrap (báo kèm)
    bq, bc = [], []
    for _ in range(2000):
        mm, ss = [], []
        for p in wc:
            x = np.asarray(cells[p]["alpha"])
            xb = x[rng.integers(0, x.size, x.size)]
            mm.append(xb.mean()); ss.append(max(xb.std(ddof=1), 1e-9) / math.sqrt(x.size))
        fb = LB.fit_models(w, mm, ss)
        bq.append(fb["q0_ms"]); bc.append(fb["c"])
    fit["q0_ci95_ms"] = [float(np.percentile(bq, 2.5)), float(np.percentile(bq, 97.5))]
    fit["c_ci95"] = [float(np.percentile(bc, 2.5)), float(np.percentile(bc, 97.5))]
    # S1–S3
    for p, c in cells.items():
        c["product_us"] = c["mean"] * c["w_ms"] * 1e3
        c["q0_cell_ms"] = (c["mean"] - fit["c"]) * c["w_ms"]
        c["pred_A"] = fit["q0_ms"] / c["w_ms"] + fit["c"]
        c["resid_A_over_se"] = (c["mean"] - c["pred_A"]) / c["se"] if c["se"] > 0 else float("nan")
    gs, gl = cells["k1b_G13S"], cells["k1b_G13L"]
    sed = math.hypot(gs["se"], gl["se"])
    s1 = dict(diff_short_minus_long=gs["mean"] - gl["mean"], se_diff=sed, z=(gs["mean"] - gl["mean"]) / sed if sed > 0 else float("nan"))
    s1["gap_dependent"] = bool(abs(s1["z"]) > 3)
    rp = cells["k1b_R387FU"]
    s2 = dict(mean_k1b=rp["mean"], mean_K1=LB.K1_U["mean_alpha_K1"], diff=rp["mean"] - LB.K1_U["mean_alpha_K1"],
              z=(rp["mean"] - LB.K1_U["mean_alpha_K1"]) / rp["se"] if rp["se"] > 0 else float("nan"))
    it = itrace(d)
    for k, v in it.get("widths", {}).items():
        v["q_total_over_q0"] = v["q_total_ms"] / fit["q0_ms"] if fit["q0_ms"] else float("nan")
    out = dict(outcome="ĐẠT" if cr["PASS"] else "KHÔNG ĐẠT", criteria=cr, fit=fit, width_cells=wc, complete=complete,
               cells={p: {k: v for k, v in c.items() if k != "alpha"} for p, c in cells.items()}, S1_gap=s1, S2_repeat=s2, S4_itrace=it,
               n_runs_total=len(rows), n_excluded=sum(len(c["excluded"]) for c in cells.values()))
    (d / "numbers_k1b.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    # hình
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    xs = np.linspace(0, 1 / 7.0, 50)
    ax.plot(xs, fit["q0_ms"] * xs + fit["c"], "-", color="#444", lw=1, label="fit q0/w + c (5 width cells)")
    ax.axhline(fit["c_B"], ls=":", color="#999", lw=1, label="constant-bias model")
    sty = dict(width=("o", "#1f5fa8"), gap_short=("v", "#c0392b"), gap_long=("^", "#c0392b"), repeat_K1=("s", "#2e8b57"))
    for p, c in cells.items():
        mk, col = sty[c["role"]]
        ax.errorbar(1 / c["w_ms"], c["mean"], yerr=1.96 * c["se"], fmt=mk, color=col, ms=5, capsize=2)
        ax.annotate(p.replace("k1b_", ""), (1 / c["w_ms"], c["mean"]), textcoords="offset points", xytext=(4, -10), fontsize=7)
    ax.set_xlabel("1 / w  (1/ms)")
    ax.set_ylabel("mean α at κ ≈ 1")
    ax.set_title("K1b: q0 = %.3f ms, c = %+.4f  (%s)" % (fit["q0_ms"], fit["c"], out["outcome"]), fontsize=9)
    ax.legend(fontsize=7, loc="upper left")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(d / "fig_k1b_alpha_invw.png", dpi=160)
    if it.get("widths"):
        fig, axs = plt.subplots(1, len(it["widths"]), figsize=(6.5, 3.0), squeeze=False)
        for axi, (k, v) in zip(axs[0], it["widths"].items()):
            axi.plot(np.array(v["profile_x_us"]) / 1e3, v["profile_y"], "-", lw=0.8)
            axi.axvline(v["x_rise50_us"] / 1e3, ls=":", color="#999"); axi.axvline((v["x_rise50_us"] + v["w_meas_us"]) / 1e3, ls=":", color="#999")
            axi.set_title("w = %d ms: q_total %.3f ms" % (int(k) // 1000, v["q_total_ms"]), fontsize=8)
            axi.set_xlabel("phase (ms)"); axi.set_ylabel("(I − I_off)/ΔI")
            axi.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(d / "fig_k1b_itrace.png", dpi=160)
    print("K1b %s: T1 %s (ΔBIC %.1f, R2w %.4f) T2 %s (q0 %.4f ms) T3 %s (c %+.5f); S1 z %.2f; S2 Δ %+.5f" % (
        out["outcome"], cr["T1"], fit["dBIC"], fit["R2w"], cr["T2"], fit["q0_ms"], cr["T3"], fit["c"], s1["z"], s2["diff"]))
    for k, v in it.get("widths", {}).items():
        print("itrace w %s: q_total %.3f ms (pre %.3f rise %.3f fall %.3f), off delay %.0f µs" % (
            k, v["q_total_ms"], v["q_pre_ms"], v["q_rise_ms"], v["q_fall_ms"], v["off_delay_us"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
