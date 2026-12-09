#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""p3r_posthoc.py — Đề tài 22, P3_REVISE (CP3 QĐ 4). Phân tích HẬU NGHIỆM / ĐỘ NHẠY trên dữ liệu đã có; không đổi kết cục nào.

  S1 (độ nhạy, R2 câu 9): khoảng MC của T2 K1 với 10^5 lượt (thủ tục analyze_k1 nguyên văn, chỉ đổi số lượt) + sai số MC
     của hai đầu khoảng khi dùng 2000 lượt (SD qua 50 lô × 2000 = 10^5 lượt).
  S2 (HN, R2 câu 12): pha θ của lược cửa sổ so với đầu train, từng run, ở ô khoá (E1 locked_*, K1 *_L ở κ 0,2/0,5);
     KS so với đều. α dự đoán từng run = r(θ đo) trên cửa sổ thật (độ trễ CNVR L = 443 µs của P2C; độ nhạy L = 753 µs).
  S3 (R2 câu 13): bảng ngân sách cho ô đại diện k1_3FFF_U (và khoảng phủ của k1_3FFF_L): thành phần, cách đánh giá, phân bố,
     đóng góp; khoảng phủ 95 % MCM (10^6 lượt) so với GUF ±1,96·u; kiểm JCGM 101 §8 (δ = nửa đơn vị chữ số có nghĩa cuối của u).
Ghi P3/p3r_posthoc.json, P3/fig_p3r_phase.png."""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
for p in (HERE, HERE / "k1", HERE / "p2c"):
    sys.path.insert(0, str(p))
import e1_host  # noqa: E402
import k1_lib as KL  # noqa: E402
import p2c_lib as PL  # noqa: E402
from scipy import stats  # noqa: E402

L_P2C, L_CHAR = 443.28, 753.0


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def k1_cell_tabs(pid, cfg, kap, rows, n_th=512):
    k, uk = kap[cfg]
    rr = sorted([r for r in rows if r["point_id"] == pid], key=lambda r: int(r["run"]))
    use = KL.classify_cell_k1(rr, cfg)[0][:30]
    ks = k + math.sqrt(3) * uk * np.linspace(-1, 1, 7)
    V, U2, tabs, geo, runs = [], [], [], [], []
    for r in use:
        z = np.load(ROOT / "P2/k1/grid/raw" / ("%s_r%02d.npz" % (pid, int(r["run"]))))
        R = PL.Run(r, z)
        V.append(float(np.var(KL.alpha_theta(R.t_fit, k * R.Tr, R.Tr, R.t0, R.P, R.w, R.n, 1024))))
        un = KL.u_norm_run(R.t, R.I, R.t0, R.I_off, R.I_plat, R.Tr, f(r.get("n_in_plat")))
        U2.append(un ** 2 if un == un else 0.0)
        tabs.append(np.stack([KL.alpha_theta(R.t_fit, kk * R.Tr, R.Tr, R.t0, R.P, R.w, R.n, n_th) for kk in ks]))
        geo.append((R.Tr, R.P, R.w, R.n))
        runs.append(R)
    Tr_m, P_m, w_m = (float(np.median([x[i] for x in geo])) for i in range(3))
    n_m = int(np.median([x[3] for x in geo]))
    sdn = KL.sd_noise(n_m, P_m, w_m, Tr_m, k, KL.SIGMA_UV[cfg])
    un2 = float(np.mean(U2))
    al = np.array([f(r["alpha_I_m3"]) for r in use])
    return dict(T=np.stack(tabs), sdn=sdn, un2=un2, V=V, al=al, runs=runs, k=k, uk=uk, ks=ks,
                sd_pred=math.sqrt(float(np.mean(V)) + sdn ** 2 + un2), geo=(Tr_m, P_m, w_m, n_m))


def band(T, sdn, un2, n_sim, rng):
    nr = T.shape[0]
    pred_sim = math.sqrt(float(T[:, 3, :].var(axis=1).mean()) + sdn ** 2 + un2)
    ki = rng.integers(0, 7, n_sim)
    ti = rng.integers(0, T.shape[2], (n_sim, nr))
    sim = T[np.arange(nr)[None, :], ki[:, None], ti] + rng.normal(0, math.sqrt(sdn ** 2 + un2), (n_sim, nr))
    return sim.std(axis=1, ddof=1) / pred_sim


def alpha_at_phase(R, kappa, L):
    """α dự đoán ở pha đo được: cửa sổ shunt [t_fit − L − T_r, + κT_r) (MODE 111: shunt trước bus), xung chữ nhật."""
    s = R.t_fit - L - R.Tr
    Tc = kappa * R.Tr
    sel = (s + Tc > R.t0 - R.Tr) & (s < R.t1 + R.Tr)
    ov = KL.S_rect(s[sel] + Tc, R.t0, R.P, R.w, R.n) - KL.S_rect(s[sel], R.t0, R.P, R.w, R.n)
    return float((R.Tr / Tc) * ov.sum() / (R.n * R.w) - 1.0)


def phase_of(R, L):
    s0 = R.t_fit[0] - L - R.Tr
    return float(((s0 - R.t0) % R.Tr) / R.Tr)


def main():
    rng = np.random.default_rng(22)
    out = dict(label="P3R hậu nghiệm/độ nhạy — không đổi kết cục (CP3 QĐ 4)")
    k1 = json.load(open(ROOT / "P2/numbers_k1.json", encoding="utf-8"))
    kap = {c: tuple(v) for c, v in k1["kappa"].items()}
    rows = list(csv.DictReader(open(ROOT / "P2/k1/grid/runs.csv", encoding="utf-8")))
    grid = {g["point_id"]: g for g in csv.DictReader(open(ROOT / "P2/K1_GRID.csv", encoding="utf-8"))}
    cache = {}
    # ---- S1
    s1 = {}
    for pid in k1["T2"]["cells"]:
        c = k1_cell_tabs(pid, grid[pid]["cfg"], kap, rows)
        cache[pid] = c
        q5 = band(c["T"], c["sdn"], c["un2"], 100000, rng)
        lots = [band(c["T"], c["sdn"], c["un2"], 2000, rng) for _ in range(50)]
        lo_l = [np.percentile(q, 2.5) for q in lots]
        hi_l = [np.percentile(q, 97.5) for q in lots]
        ratio = k1["cells"][pid]["ratio"]
        lo5, hi5 = float(np.percentile(q5, 2.5)), float(np.percentile(q5, 97.5))
        s1[pid] = dict(ratio=ratio, band_2000_reported=[k1["cells"][pid]["lo"], k1["cells"][pid]["hi"]], band_1e5=[lo5, hi5],
                       mc_sd_lo_2000=float(np.std(lo_l, ddof=1)), mc_sd_hi_2000=float(np.std(hi_l, ddof=1)),
                       in_band_1e5=bool(lo5 <= ratio <= hi5))
        print("S1 %-10s ratio %.4f band2000 [%.3f; %.3f] band1e5 [%.4f; %.4f] MC-SD(hi,2000) %.4f in1e5 %s" % (
            pid, ratio, k1["cells"][pid]["lo"], k1["cells"][pid]["hi"], lo5, hi5, s1[pid]["mc_sd_hi_2000"], s1[pid]["in_band_1e5"]))
    out["S1_T2_band_mc"] = dict(cells=s1, n_out_1e5=sum(not v["in_band_1e5"] for v in s1.values()))
    # ---- S2
    s2 = {}
    for pid in ("k1_3FEF_L", "k1_3FFF_L"):
        c = cache.get(pid) or k1_cell_tabs(pid, grid[pid]["cfg"], kap, rows)
        cache[pid] = c
        ph = [phase_of(R, L_P2C) for R in c["runs"]]
        ap = np.array([alpha_at_phase(R, c["k"], L_P2C) for R in c["runs"]])
        ap2 = np.array([alpha_at_phase(R, c["k"], L_CHAR) for R in c["runs"]])
        s2[pid] = dict(source="K1", kappa=c["k"], phases=ph, ks_D=float(stats.kstest(ph, "uniform").statistic),
                       ks_p=float(stats.kstest(ph, "uniform").pvalue), alpha_obs=c["al"].tolist(), alpha_pred=ap.tolist(),
                       rms_resid=float(np.sqrt(np.mean((c["al"] - ap) ** 2))), corr=float(np.corrcoef(c["al"], ap)[0, 1]),
                       slope=float(np.polyfit(ap, c["al"], 1)[0]), rms_resid_L753=float(np.sqrt(np.mean((c["al"] - ap2) ** 2))),
                       sd_obs=float(c["al"].std(ddof=1)))
    e1rows = list(csv.DictReader(open(ROOT / "P2/e1/runs.csv", encoding="utf-8")))
    for pid in ("locked_x0.20_D10", "locked_x0.50_D25", "locked_x1.00_D25", "locked_x1.50_D25"):
        rr = sorted([r for r in e1rows if r["point_id"] == pid and not r.get("error")], key=lambda r: int(r["run"]))[:30]
        Rs = [PL.Run(r, np.load(ROOT / "P2/e1/raw" / ("%s_r%02d.npz" % (pid, int(r["run"]))))) for r in rr]
        al = np.array([R.alpha for R in Rs])
        ph = [phase_of(R, L_P2C) for R in Rs]
        ap = np.array([alpha_at_phase(R, 0.5, L_P2C) for R in Rs])
        ap2 = np.array([alpha_at_phase(R, 0.5, L_CHAR) for R in Rs])
        s2[pid] = dict(source="E1", kappa=0.5, phases=ph, ks_D=float(stats.kstest(ph, "uniform").statistic),
                       ks_p=float(stats.kstest(ph, "uniform").pvalue), alpha_obs=al.tolist(), alpha_pred=ap.tolist(),
                       rms_resid=float(np.sqrt(np.mean((al - ap) ** 2))), corr=float(np.corrcoef(al, ap)[0, 1]),
                       slope=float(np.polyfit(ap, al, 1)[0]), rms_resid_L753=float(np.sqrt(np.mean((al - ap2) ** 2))),
                       sd_obs=float(al.std(ddof=1)))
    for pid, v in s2.items():
        print("S2 %-18s KS D %.3f p %.3g; α pred vs obs: r %.3f slope %.3f RMS resid %.4f (SD obs %.4f; L753 %.4f)" % (
            pid, v["ks_D"], v["ks_p"], v["corr"], v["slope"], v["rms_resid"], v["sd_obs"], v["rms_resid_L753"]))
    out["S2_phase"] = s2
    # ---- S3 budget
    s3 = {}
    for pid in ("k1_3FFF_U", "k1_3FFF_L"):
        c = cache.get(pid) or k1_cell_tabs(pid, grid[pid]["cfg"], kap, rows)
        T = c["T"]
        nr = T.shape[0]
        M = 1000000
        ri = rng.integers(0, nr, M); ki = rng.integers(0, 7, M); ti = rng.integers(0, T.shape[2], M)
        a_alias = T[ri, ki, ti]
        a_alias_k0 = T[ri, 3, ti]
        noise = rng.normal(0, c["sdn"], M)
        norm = rng.normal(0, math.sqrt(c["un2"]), M)
        a = a_alias + noise + norm
        u = float(a.std())
        lo, hi = np.percentile(a, [2.5, 97.5])
        srt = np.sort(a); m95 = int(0.95 * M)
        wid = srt[m95:] - srt[:M - m95]; j = int(np.argmin(wid))
        # JCGM 101 §8: δ = 1/2 đơn vị của chữ số có nghĩa cuối của u (2 chữ số có nghĩa)
        e = math.floor(math.log10(u)) - 1
        delta = 0.5 * 10 ** e
        d_lo, d_hi = abs(-1.96 * u - lo), abs(1.96 * u - hi)
        comp = dict(
            aliasing=dict(how="Eq. (2) at measured window starts, θ ~ U[0,T_r)", eval="model, θ rectangular (Type B)",
                          dist="arcsine-like" if pid.endswith("L") else "non-Gaussian", u=float(a_alias_k0.std())),
            kappa=dict(how="κ̂ ± √3·u_κ rectangular", eval="Type B", dist="rectangular", value=c["k"], u_kappa=c["uk"],
                       u=float(math.sqrt(max(a_alias.var() - a_alias_k0.var(), 0.0)))),
            noise=dict(how="converter noise σ = 2.89 µV per conversion, propagated through Eq. (1)", eval="Type A (rig data)",
                       dist="normal", u=c["sdn"]),
            reference_step=dict(how="ΔI from the plateau of the same run", eval="Type A", dist="normal", u=math.sqrt(c["un2"])),
            Tr=dict(how="LS slope of CNVR labels", eval="Type A", dist="normal", u=0.0, note="se(T_r) < 0.01 µs: negligible"),
            shunt=dict(how="nominal 0.1 Ω", eval="Type B", dist="rectangular", u=0.0, note="cancels in α"))
        s3[pid] = dict(geometry=dict(Tr_us=c["geo"][0], P_us=c["geo"][1], w_us=c["geo"][2], n=c["geo"][3], kappa=c["k"]),
                       components=comp, u_combined_mcm=u, sd_pred=c["sd_pred"], mean_mcm=float(a.mean()),
                       ci95_symmetric=[float(lo), float(hi)], ci95_shortest=[float(srt[j]), float(srt[j + m95])],
                       guf_k196=[-1.96 * u, 1.96 * u], jcgm101_delta=delta, d_low=d_lo, d_high=d_hi,
                       guf_valid=bool(d_lo <= delta and d_hi <= delta), n_mcm=M)
        print("S3 %s u %.5f sym95 [%.5f; %.5f] shortest [%.5f; %.5f] GUF ±%.5f δ %.1e d %.1e/%.1e valid %s" % (
            pid, u, lo, hi, srt[j], srt[j + m95], 1.96 * u, delta, d_lo, d_hi, s3[pid]["guf_valid"]))
    out["S3_budget"] = s3
    json.dump(out, open(ROOT / "P3/p3r_posthoc.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for pid, v in s2.items():
        axs[0].hist(v["phases"], bins=10, range=(0, 1), histtype="step", label=pid.replace("_x", " x"))
        axs[1].plot(v["alpha_pred"], v["alpha_obs"], "o", ms=3, label=pid.replace("_x", " x"))
    lim = [min(min(v["alpha_pred"]) for v in s2.values()), max(max(v["alpha_pred"]) for v in s2.values())]
    axs[1].plot(lim, lim, "k-", lw=0.6)
    axs[0].set_xlabel("window phase θ/T_r at train start"); axs[0].set_ylabel("runs")
    axs[1].set_xlabel("α predicted at measured phase"); axs[1].set_ylabel("α observed")
    axs[0].legend(fontsize=5.5); axs[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(ROOT / "P3/fig_p3r_phase.png", dpi=160)
    return 0


if __name__ == "__main__":
    sys.exit(main())
