#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""hn_k1b_itrace.py — HN (hậu nghiệm, không thuộc kết cục K1b). P3R 09-12-2026.

Vì sao: S4 đã băm (analyze_k1b.itrace) cho NaN trên dữ liệu thật vì
  (a) file plat_w*.npz không có mẫu ON nào (I > 60 mA: 0/2048) — vòng đệm 2048 nhãn ở 0x3805 (≈ 4,1 s) đã bị
      ghi đè trước MDUMP, nên I_plat không có;
  (b) nhãn trong MDUMP không đơn điệu (vòng đệm trả theo thứ tự vòng), và chỉ ≈ 400/900 nhãn rơi vào train.
Tiêu chí viết trước khi xem kết quả: dùng đúng thuật toán S4 (gấp pha theo P, nền cục bộ trong khoảng nghỉ,
q_pre 5 ms trước sườn lên, q_fall 30 ms sau sườn xuống), chỉ đổi hai chỗ: sắp nhãn theo thời gian, và
I_plat = trung vị các mẫu > 60 mA trong train, I_off = trung bình các mẫu trước t0 của train.
So q_total với q0 của K1b (0,437 ms) chỉ để mô tả; không có ngưỡng ĐẠT/KHÔNG.
Ra P3/k1b/hn_k1b_itrace.json và P3/k1b/fig_k1b_itrace_hn.png."""
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def main():
    d = ROOT / (sys.argv[1] if len(sys.argv) > 1 else "P3/k1b")
    meta = json.load(open(d / "itrace" / "itrace.json", encoding="utf-8"))
    out = dict(label="HN — không thuộc kết cục K1b", why="S4 đã băm cho NaN: plateau không có mẫu ON; nhãn vòng đệm không đơn điệu",
               widths={})
    prof = {}
    for wus in sorted({t["w_us"] for t in meta["trains"]}):
        trs = []
        for tr in [t for t in meta["trains"] if t["w_us"] == wus]:
            z = np.load(d / "itrace" / (tr["tag"] + ".npz"))
            o = np.argsort(z["t_us"])
            trs.append(dict(t=z["t_us"][o], I=z["I_mA"][o], t0=float(z["t0_us"]), P=float(z["P_us"]), n=int(z["n"]),
                            w=float(z["sum_on_us"]) / int(z["n"]), span=float(z["span_us"])))
        hi = np.concatenate([x["I"][(x["t"] >= x["t0"]) & (x["t"] <= x["t0"] + x["span"]) & (x["I"] > 60)] for x in trs])
        lo = np.concatenate([x["I"][x["t"] < x["t0"] - 0.2e6] for x in trs])
        I_plat, I_off = float(np.median(hi)), float(np.mean(lo))
        dI = I_plat - I_off
        ph, y = [], []
        for x in trs:
            u = x["t"] - x["t0"]
            k = np.floor(u / x["P"])
            m = (k >= 0) & (k <= x["n"] - 1)
            ph.append(u[m] - k[m] * x["P"]); y.append((x["I"][m] - I_off) / dI)
        ph, y = np.concatenate(ph), np.concatenate(y)
        P, w = float(np.median([x["P"] for x in trs])), float(np.mean([x["w"] for x in trs]))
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
        gapm = (xc > x_f + 30000) & (xc < x_r + P - 5000)
        b = float(np.mean(ym[gapm])) if gapm.sum() >= 5 else 0.0
        yc = (ym - b) / (1.0 - b)
        pre = (xc >= x_r - 5000) & (xc < x_r)
        ins = (xc >= x_r) & (xc < x_r + w)
        post = (xc >= x_r + w) & (xc < x_r + w + 30000)
        q_pre, q_rise, q_fall = (float(np.sum(yc[pre]) * bw / 1e3), float(np.sum(yc[ins] - 1.0) * bw / 1e3),
                                 float(np.sum(yc[post]) * bw / 1e3))
        out["widths"][str(wus)] = dict(n_trains=len(trs), n_samples_folded=int(y.size), bins_empty=int((~ok).sum()), bin_us=bw,
                                       P_us=P, w_meas_us=w, I_off_mA=I_off, I_plat_mA=I_plat, gap_baseline=b,
                                       q_total_ms=q_pre + q_rise + q_fall, q_pre_ms=q_pre, q_rise_ms=q_rise, q_fall_ms=q_fall,
                                       x_rise50_us=float(x_r), off_delay_us=float(x_f - x_r - w))
        prof[wus] = (xc, yc, x_r)
    json.dump(out, open(d / "hn_k1b_itrace.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, len(prof), figsize=(9, 3.2))
    for a, (wus, (xc, yc, xr)) in zip(np.atleast_1d(ax), prof.items()):
        m = (xc > xr - 8000) & (xc < xr + wus + 20000)
        a.plot((xc[m] - xr) / 1e3, yc[m], lw=1)
        a.axvspan(0, wus / 1e3, color="0.9")
        a.set_xlabel("t − rising edge (ms)"); a.set_title("w = %d ms (HN)" % (wus // 1000))
    np.atleast_1d(ax)[0].set_ylabel("I / I_plat (baseline-corrected)")
    fig.tight_layout(); fig.savefig(d / "fig_k1b_itrace_hn.png", dpi=160)
    for k, v in out["widths"].items():
        print("HN itrace w %s: q_total %.3f ms (pre %.3f rise %.3f fall %.3f); off delay %.0f µs; I_plat %.1f mA; bins rỗng %d" % (
            k, v["q_total_ms"], v["q_pre_ms"], v["q_rise_ms"], v["q_fall_ms"], v["off_delay_us"], v["I_plat_mA"], v["bins_empty"]))


if __name__ == "__main__":
    sys.exit(main())
