#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""analyze_e1.py — Đề tài 22, P2B: phân tích E1 đúng PREREG prereg-e1-v1 §5–§8, §10 + ANALYSIS_NOTE_E1_22 (a)–(c).
Viết, chạy thử trên dữ liệu giả lập và tag (`e1-analysis-v1`) TRƯỚC run đầu. Sau run đầu không sửa logic.

Định nghĩa đã chốt ở đây (PREREG không nói chi tiết hơn):
  * run hợp lệ = không bị luật §10 loại (e1_campaign.classify_cell); ô có > 3 run loại = "không đủ dữ liệu", ra khỏi luật
    toàn lưới; mỗi ô dùng tối đa `reps` (30) run hợp lệ đầu tiên theo thứ tự thời gian.
  * §7: run "F" khi hồi quy nhãn CNVR trong train hợp lệ (≥ 50 nhãn, phần dư rms ≤ 3 × 320 µs, không khe > 2 T_r) →
    V_pred,i = sd_pred_m2_run²; ngược lại "U" → V_pred,i = sd_pred_M2(lưới)², có cờ.
  * §5.1: SD_obs = SD mẫu (ddof 1) của alpha_I_m3; SD_pred² = trung bình V_pred,i + sd_noise(lưới)²; PASS khi
    SD_obs/SD_pred ∈ [lo_accept; hi_accept] của lưới.
  * §5.2: E1 ĐẠT khi số ô FAIL (trong các ô đủ dữ liệu) ≤ k_allowed của tóm tắt lưới (5).
  * §5.3: OLS α_i² = a + b·V_pred,i trên mọi run hợp lệ nhóm locked/kband/multibeat; khoảng 95 % của b = bootstrap
    percentile theo run (10 000 lượt, --seed); kèm khoảng t của OLS. ĐẠT khi khoảng bootstrap chứa 1.
  * §5.4: |mean α| ≤ 2·SE + cận(δ_sw) + cận(δ_T) + cận(δ_dc); cận δ_sw = 1 µs / w; δ_T = max|ΔT_run|·50 ppm/°C;
    δ_dc = R_src·I_on·(1 − D)/V_on (dcdc_check, R_src trung bình). Báo kèm (PREREG §5.4).
  * §6: cặp n chẵn/lẻ — mỗi ô so với khoảng Model 2 (lưới) và khoảng nhiễu (χ29 quanh sd_noise).
  * §8: GUF y ± 2u_c (u_c² = s²/N + Σ (cận/√3)²) so với khoảng đối xứng 95 % của MCM (M = 200 000; Student-t cho phần A,
    chữ nhật cho δ_sw, δ_T, δ_dc); δ theo JCGM 101 7.9.2 với n_dig = 2.
Usage: python code/analyze_e1.py --runs P2/e1/runs.csv --raw P2/e1/raw --out P2 --seed 22
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import e1_host  # noqa: E402
from e1_campaign import classify_cell  # noqa: E402

TAU_SRC_MS = 9.065          # ANALYSIS_NOTE (từ dcdc_check.json, C = 2200 µF)
JITTER_US = 320.0
TCR = 50e-6
U_SW_US = 1.0
T_SH_US = T_BUS_US = 68100.0


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def regression_ok(t_us, t0, t1, tr):
    t = np.asarray(t_us, float)
    t = t[(t >= t0 - tr) & (t <= t1 + tr)]
    if t.size < 50:
        return False, dict(n=int(t.size))
    d = np.diff(t)
    k = np.concatenate([[0], np.cumsum(np.round(d / tr))])
    if np.max(np.round(d / tr)) > 2:
        return False, dict(n=int(t.size), gap=float(np.max(d / tr)))
    p = np.polyfit(k, t, 1)
    res = float(np.std(t - np.polyval(p, k)))
    return res <= 3 * JITTER_US, dict(n=int(t.size), resid_rms_us=res)


def jump_metrics(npz, row):
    """ANALYSIS_NOTE (a)."""
    t, i = npz["t_us"], npz["I_mA"]
    t0, t1 = float(npz["t0_us"]), float(npz["t1_us"])
    tr = f(row["Tr_us"]); tc = tr / 2
    s, e = e1_host.shunt_windows(t, T_SH_US, T_BUS_US)
    n = int(f(row["n_pulse"])); P = f(row["P_us"]); w = (t1 - t0 - (n - 1) * P) if n > 0 else float("nan")
    ip = f(row["I_plat_A"]) * 1e3
    # DEV-1 (ANALYSIS_DEVIATIONS.md): MDUMP bắt đầu trong plateau, mẫu trước t0 là I_on, không phải I_off.
    i_off = f(row["P_off_W"]) / max(f(row["Vbus_plat_V"]), 1e-9) * 1e3
    inside, gapw = [], []
    for k in range(len(s)):
        if s[k] < t0 or e[k] > t1:
            continue
        j = math.floor((s[k] - t0) / P)
        ps, pe = t0 + j * P, t0 + j * P + w
        if s[k] >= ps and e[k] <= pe:
            inside.append(i[k])
        elif s[k] >= pe and e[k] <= t0 + (j + 1) * P:
            gapw.append(i[k])
    J = float(np.median(inside)) / ip - 1 if inside and ip else float("nan")
    O = (float(np.median(gapw)) - i_off) / ip if gapw and ip else float("nan")
    flag = (not math.isnan(J) and abs(J) > 0.05) or (not math.isnan(O) and abs(O) > 0.05)
    return dict(J=J, O=O, n_inside=len(inside), n_gap=len(gapw), flag=bool(flag))


def chi_band(df):
    return math.sqrt(stats.chi2.ppf(0.025, df) / df), math.sqrt(stats.chi2.ppf(0.975, df) / df)


def jcgm_check(alpha, bounds, rng, M=200000):
    a = np.asarray(alpha, float); N = a.size
    y, s = float(a.mean()), float(a.std(ddof=1))
    uA = s / math.sqrt(N)
    uc = math.sqrt(uA ** 2 + sum((b / math.sqrt(3)) ** 2 for b in bounds))
    U = 2 * uc
    draw = y + uA * rng.standard_t(N - 1, M)
    for b in bounds:
        draw = draw + rng.uniform(-b, b, M)
    lo, hi = np.quantile(draw, [0.025, 0.975])
    l = math.floor(math.log10(uc)) - 1 if uc > 0 else -12        # u_c với 2 chữ số có nghĩa: c × 10^l
    delta = 0.5 * 10 ** l
    dl, dh = abs(y - U - lo), abs(y + U - hi)
    return dict(y=y, u_c=uc, GUF=[y - U, y + U], MCM=[float(lo), float(hi)], delta=delta, d_low=dl, d_high=dh,
                GUF_valid=bool(dl <= delta and dh <= delta))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="P2/e1/runs.csv")
    ap.add_argument("--raw", default="P2/e1/raw")
    ap.add_argument("--grid", default="P2/E1_GRID_SHORT10.csv")
    ap.add_argument("--grid-summary", default="P2/e1_grid_short10_summary.json")
    ap.add_argument("--dcdc", default="P2/rig_char_20261204/dcdc_check.json")
    ap.add_argument("--out", default="P2")
    ap.add_argument("--reps", type=int, default=30)
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--label", default="")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True)
    grid = {r["point_id"]: r for r in csv.DictReader(open(ROOT / a.grid, encoding="utf-8"))}
    gsum = json.load(open(ROOT / a.grid_summary, encoding="utf-8"))
    k_allowed = int(gsum["k_allowed"])
    dc = json.load(open(ROOT / a.dcdc, encoding="utf-8"))
    r_src = float(np.mean([x["R_src_ohm"] for x in dc])); v_on = float(np.mean([x["V_on"] for x in dc]))
    i_on = float(np.mean([x["I_on_A"] for x in dc]))
    runs = list(csv.DictReader(open(ROOT / a.runs, encoding="utf-8")))
    raw = ROOT / a.raw

    cells, excl_list, allrun = {}, [], []
    for pid, g in grid.items():
        rr = sorted([r for r in runs if r["point_id"] == pid], key=lambda r: int(r["run"]))
        valid, exc = classify_cell(rr)
        for r, why in exc:
            excl_list.append(dict(point_id=pid, run=int(r["run"]), kind=r.get("kind"), reasons=why))
        use = valid[:a.reps]
        c = dict(point_id=pid, role=g["role"], w_ms=f(g["w_ms"]), D_pct=f(g["D_actual_pct"]), n_lock=int(g["n_pulses"]),
                 attempts=len(rr), n_valid=len(valid), n_excluded=len(exc), n_used=len(use),
                 insufficient=bool(len(exc) > 3 or len(use) < 2), lo=f(g["lo_accept"]), hi=f(g["hi_accept"]),
                 sd_noise=f(g["sd_noise"]), sd_M2_grid=f(g["sd_pred_M2"]), sd_M1_grid=f(g["sd_pred_M1"]))
        c["w_over_tau"] = c["w_ms"] / TAU_SRC_MS
        c["rig_limited_zone"] = bool(c["w_ms"] < 3 * TAU_SRC_MS)
        vp, al, modes, Ks, jumps, dT = [], [], [], [], [], []
        for r in use:
            al.append(f(r["alpha_I_m3"]))
            Ks.append(f(r["K"]))
            p = raw / ("%s_r%02d.npz" % (pid, int(r["run"])))
            mode = "U"
            if p.exists():
                z = np.load(p)
                ok, _ = regression_ok(z["t_us"], float(z["t0_us"]), float(z["t1_us"]), f(r["Tr_us"]))
                mode = "F" if ok else "U"
                jm = jump_metrics(z, r)
            else:
                jm = dict(J=float("nan"), O=float("nan"), n_inside=0, n_gap=0, flag=False)
            jumps.append(jm)
            v = f(r["sd_pred_m2_run"]) ** 2 if mode == "F" else c["sd_M2_grid"] ** 2
            vp.append(v); modes.append(mode)
            tp = [f(x) for x in str(r["T_plat_C"]).split(";") if x]; tt = [f(x) for x in str(r["T_train_C"]).split(";") if x]
            dT.append(max((abs(x - y) for x, y in zip(tp, tt)), default=0.0))
            allrun.append(dict(point_id=pid, role=g["role"], alpha=al[-1], V_pred=v, K=Ks[-1]))
        if len(al) >= 2:
            sd_obs = float(np.std(al, ddof=1))
            sd_pred = math.sqrt(float(np.mean(vp)) + c["sd_noise"] ** 2)
            ratio = sd_obs / sd_pred if sd_pred > 0 else float("nan")
            c.update(sd_obs=sd_obs, sd_pred=sd_pred, ratio=ratio, PASS=bool(c["lo"] <= ratio <= c["hi"]),
                     mean_alpha=float(np.mean(al)), se=sd_obs / math.sqrt(len(al)), K_med=float(np.nanmedian(Ks)),
                     n_F=modes.count("F"), n_U=modes.count("U"))
            nl, nh = chi_band(len(al) - 1)
            r_noise = sd_obs / c["sd_noise"] if c["sd_noise"] > 0 else float("nan")
            c.update(ratio_vs_noise=r_noise, noise_band=[nl, nh], in_noise_band=bool(nl <= r_noise <= nh))
            b_sw = U_SW_US / (c["w_ms"] * 1e3)
            b_T = max(dT) * TCR
            b_dc = r_src * i_on * (1 - c["D_pct"] / 100) / v_on
            c.update(bound_sw=b_sw, bound_T=b_T, bound_dc=b_dc,
                     crit4_PASS=bool(abs(c["mean_alpha"]) <= 2 * c["se"] + b_sw + b_T + b_dc))
            c["jcgm"] = jcgm_check(al, [b_sw, b_T, b_dc], rng)
            fl = [j for j in jumps if j["flag"]]
            c["jump_flags"] = len(fl)
            keep = [x for x, j in zip(al, jumps) if not j["flag"]]
            keepv = [x for x, j in zip(vp, jumps) if not j["flag"]]
            c["ratio_nojump"] = (float(np.std(keep, ddof=1)) / math.sqrt(float(np.mean(keepv)) + c["sd_noise"] ** 2)) if len(keep) >= 2 else float("nan")
            c["J_med"] = float(np.nanmedian([j["J"] for j in jumps])) if any(not math.isnan(j["J"]) for j in jumps) else float("nan")
        else:
            c.update(sd_obs=float("nan"), sd_pred=float("nan"), ratio=float("nan"), PASS=False)
        c["interpretation"] = ("" if c.get("PASS") or c["insufficient"] else
                               ("rig-limited" if c["rig_limited_zone"] else "chống Model 2"))
        cells[pid] = c

    ok_cells = [c for c in cells.values() if not c["insufficient"]]
    n_fail = sum(1 for c in ok_cells if not c["PASS"])
    e1_pass = n_fail <= k_allowed

    # §5.3 SD(K)
    sel = [r for r in allrun if r["role"].split(" ")[0] in ("locked", "kband", "multibeat")]
    x = np.array([r["V_pred"] for r in sel]); y = np.array([r["alpha"] ** 2 for r in sel])
    slope = dict(n=int(x.size))
    if x.size >= 3:
        lr = stats.linregress(x, y)
        tq = stats.t.ppf(0.975, x.size - 2)
        bs = []
        for _ in range(10000):
            ii = rng.integers(0, x.size, x.size)
            if np.ptp(x[ii]) > 0:
                bs.append(np.polyfit(x[ii], y[ii], 1)[0])
        lo, hi = np.quantile(bs, [0.025, 0.975])
        slope.update(b=float(lr.slope), a=float(lr.intercept), ci_t=[float(lr.slope - tq * lr.stderr), float(lr.slope + tq * lr.stderr)],
                     ci_boot=[float(lo), float(hi)], PASS=bool(lo <= 1 <= hi))

    # §6 cặp
    pairs = []
    for pid in grid:
        if "_pair_n" in pid:
            base = pid.split("_pair_n")[0]
            pairs.append(dict(even=base, odd=pid, cells=[cells.get(base), cells.get(pid)]))

    # (b) Spearman
    rr_ = [(c["w_over_tau"], abs(math.log(c["ratio"]))) for c in ok_cells if c.get("ratio", 0) > 0]
    sp = stats.spearmanr([u for u, _ in rr_], [v for _, v in rr_]) if len(rr_) > 2 else None

    numbers = dict(label=a.label, seed=a.seed, k_allowed=k_allowed, n_cells=len(cells), n_ok=len(ok_cells), n_fail=n_fail,
                   E1="ĐẠT" if e1_pass else "KHÔNG ĐẠT", n_insufficient=len(cells) - len(ok_cells),
                   fail_rig_limited=sum(1 for c in ok_cells if c["interpretation"] == "rig-limited"),
                   fail_against_M2=sum(1 for c in ok_cells if c["interpretation"] == "chống Model 2"),
                   slope=slope, spearman=(dict(rho=float(sp.statistic), p=float(sp.pvalue)) if sp else None),
                   tau_src_ms=TAU_SRC_MS, R_src=r_src, n_runs_total=len(runs), n_excluded=len(excl_list),
                   cells=cells, excluded=excl_list)
    (out / "numbers_e1.json").write_text(json.dumps(numbers, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    write_md(out, numbers, pairs)
    figs(out, cells, allrun)
    print("E1 %s: %d/%d ô FAIL (cho phép %d); slope %s; xem %s" % (numbers["E1"], n_fail, len(ok_cells), k_allowed,
                                                                    slope.get("ci_boot"), out / "E1_RESULTS_22.md"))
    return 0


def fmt(x, n=4):
    return "—" if x is None or (isinstance(x, float) and math.isnan(x)) else ("%.*g" % (n, x) if isinstance(x, float) else str(x))


def write_md(out, N, pairs):
    L = ["# E1_RESULTS_22 — Kết quả chiến dịch E1 (PREREG prereg-e1-v1)%s" % ((" — " + N["label"]) if N["label"] else ""), "",
         "**Kết cục (PREREG §5.2): E1 %s** — %d/%d ô đủ dữ liệu ngoài khoảng, cho phép ≤ %d. Ô không đủ dữ liệu: %d." % (
             N["E1"], N["n_fail"], N["n_ok"], N["k_allowed"], N["n_insufficient"]),
         "Ô trượt: rig-limited %d, chống Model 2 %d (ANALYSIS_NOTE (c), chỉ diễn giải)." % (N["fail_rig_limited"], N["fail_against_M2"]), "",
         "## Bảng 39 ô (§5.1, §7, §10)", "",
         "| Ô | n | K đo (trung vị) | SD_obs | SD_pred | tỉ số | khoảng | KQ | F/U | run dùng / loại | w/τ_src | diễn giải |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in N["cells"].values():
        L.append("| %s | %d | %s | %s | %s | %s | [%.3f; %.3f] | %s | %s/%s | %d / %d | %.2f | %s |" % (
            c["point_id"], c["n_lock"], fmt(c.get("K_med")), fmt(c.get("sd_obs")), fmt(c.get("sd_pred")), fmt(c.get("ratio")),
            c["lo"], c["hi"], "không đủ" if c["insufficient"] else ("PASS" if c.get("PASS") else "FAIL"),
            c.get("n_F", 0), c.get("n_U", 0), c["n_used"], c["n_excluded"], c["w_over_tau"], c["interpretation"]))
    s = N["slope"]
    L += ["", "## §5.3 Đường SD(K)", "",
          "OLS α² = a + b·V_pred trên %d run (locked/kband/multibeat): b = %s, khoảng bootstrap 95 %% %s, khoảng t %s ⇒ **%s**." % (
              s.get("n", 0), fmt(s.get("b")), s.get("ci_boot"), s.get("ci_t"), "ĐẠT" if s.get("PASS") else "KHÔNG ĐẠT"),
          "", "## §6 Cặp n chẵn/lẻ (Model 1 vs Model 2)", "",
          "| Ô | n | SD_obs | SD_noise | SD_obs/SD_noise (khoảng nhiễu) | SD_obs/SD_pred M2 (khoảng) | M2 lưới |", "|---|---|---|---|---|---|---|"]
    for p in pairs:
        for c in p["cells"]:
            if c:
                L.append("| %s | %d | %s | %s | %s [%s] | %s [%.3f; %.3f] | %s |" % (
                    c["point_id"], c["n_lock"], fmt(c.get("sd_obs")), fmt(c["sd_noise"]), fmt(c.get("ratio_vs_noise")),
                    ", ".join("%.3f" % v for v in c.get("noise_band", [])), fmt(c.get("ratio")), c["lo"], c["hi"], fmt(c["sd_M2_grid"])))
    L += ["", "Model 1 đúng ⇔ cả hai ô cặp n = 127 nằm trong khoảng nhiễu; Model 2 đúng ⇔ ô n = 127 trong khoảng M2 và ô n = 126 trong khoảng của nó.",
          "", "## §8 JCGM 101 §8 từng ô", "", "| Ô | ȳ | u_c | GUF 95 % | MCM 95 % | δ | GUF hợp lệ |", "|---|---|---|---|---|---|---|"]
    for c in N["cells"].values():
        j = c.get("jcgm")
        if j:
            L.append("| %s | %s | %s | [%s; %s] | [%s; %s] | %s | %s |" % (c["point_id"], fmt(j["y"]), fmt(j["u_c"], 2), fmt(j["GUF"][0]), fmt(j["GUF"][1]),
                                                                    fmt(j["MCM"][0]), fmt(j["MCM"][1]), fmt(j["delta"], 2), "có" if j["GUF_valid"] else "không → MCM"))
    L += ["", "## §5.4 Trung bình (báo kèm; cận δ_dc lớn, PREREG §5.4)", "", "| Ô | mean α | 2SE | cận δ_sw | cận δ_T | cận δ_dc | ĐẠT |", "|---|---|---|---|---|---|---|"]
    for c in N["cells"].values():
        if "crit4_PASS" in c:
            L.append("| %s | %s | %s | %s | %s | %s | %s |" % (c["point_id"], fmt(c["mean_alpha"]), fmt(2 * c["se"]), fmt(c["bound_sw"], 2),
                                                               fmt(c["bound_T"], 2), fmt(c["bound_dc"], 3), "có" if c["crit4_PASS"] else "không"))
    sp = N["spearman"]
    L += ["", "## ANALYSIS_NOTE (khám phá; không đổi tiêu chí chính)", "",
          "(a) Bước nhảy trong run: | Ô | run có cờ | J trung vị | tỉ số khi bỏ run có cờ |", "|---|---|---|---|"]
    for c in N["cells"].values():
        L.append("| %s | %s | %s | %s |" % (c["point_id"], c.get("jump_flags", "—"), fmt(c.get("J_med")), fmt(c.get("ratio_nojump"))))
    L += ["", "(b) Tỉ số theo w/τ_src: xem bảng chính và `fig_e1_ratio_wtau.png`. Spearman |ln tỉ số| vs w/τ_src: %s." % (
        ("ρ = %.3f, p = %.3g" % (sp["rho"], sp["p"])) if sp else "—"),
          "", "(c) Diễn giải ô trượt: cột 'diễn giải' của bảng chính (τ_src = %.3f ms, ngưỡng 3τ = %.2f ms)." % (N["tau_src_ms"], 3 * N["tau_src_ms"]),
          "", "## Run bị loại (§10)", "", "| Ô | run | loại | lý do |", "|---|---|---|---|"]
    for e in N["excluded"]:
        L.append("| %s | %d | %s | %s |" % (e["point_id"], e["run"], e["kind"], "; ".join(e["reasons"])))
    L += ["", "Hình: `fig_e1_sd.png` (SD_obs vs SD_pred, log–log, y = x; ô rig-limited đánh dấu), `fig_e1_sdK.png` (SD theo K), `fig_e1_ratio_wtau.png`."]
    (out / "E1_RESULTS_22.md").write_text("\n".join(L) + "\n", encoding="utf-8")


def figs(out, cells, allrun):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cs = [c for c in cells.values() if c.get("sd_obs", float("nan")) == c.get("sd_obs") and c.get("sd_pred", 0) > 0]
    fig, ax = plt.subplots(figsize=(5.5, 5))
    for c in cs:
        mk = "s" if c["rig_limited_zone"] else "o"
        col = "#1f6feb" if c.get("PASS") else "#d1242f"
        ax.errorbar(c["sd_pred"], c["sd_obs"], yerr=[[c["sd_obs"] - c["lo"] * c["sd_pred"]] if c["sd_obs"] > c["lo"] * c["sd_pred"] else [0],
                                                     [max(c["hi"] * c["sd_pred"] - c["sd_obs"], 0)]], fmt=mk, color=col, ms=5, lw=0.8)
    v = [c["sd_pred"] for c in cs] + [c["sd_obs"] for c in cs]
    lim = [min(v) * 0.7, max(v) * 1.4]
    ax.plot(lim, lim, "k-", lw=0.8); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("SD_pred (Model 2)"); ax.set_ylabel("SD_obs"); ax.set_title("E1: ô = chấm; vuông = w < 3τ_src; đỏ = FAIL", fontsize=9)
    fig.tight_layout(); fig.savefig(out / "fig_e1_sd.png", dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 4))
    kc = [c for c in cs if c.get("K_med", 0) > 0]
    ax.plot([c["K_med"] for c in kc], [c["sd_obs"] for c in kc], "o", label="SD_obs", ms=4)
    ax.plot([c["K_med"] for c in kc], [c["sd_pred"] for c in kc], "x", label="SD_pred (M2)", ms=5)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("K đo (trung vị)"); ax.set_ylabel("SD(α)"); ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(out / "fig_e1_sdK.png", dpi=150); plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot([c["w_over_tau"] for c in cs], [c["ratio"] for c in cs], "o", ms=4)
    ax.axvline(3, color="k", lw=0.8, ls="--"); ax.axhline(1, color="k", lw=0.5)
    ax.set_xscale("log"); ax.set_xlabel("w / τ_src"); ax.set_ylabel("SD_obs / SD_pred")
    fig.tight_layout(); fig.savefig(out / "fig_e1_ratio_wtau.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
