#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P2C (khám phá, hậu nghiệm): H1–H4, ba ô lẻ, mô hình gộp, kiểm chéo hai nửa. Theo P2/P2C_PLAN_22.md.
Cần P2/p2c/r0.json, r0_A.json, r0_B.json (code/p2c/p2c_r0.py). Ghi P2/numbers_p2c.json + hình P2/p2c/fig_*.png.
Usage: python code/p2c/p2c_hyp.py --seed 22"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p2c_lib as L  # noqa: E402

NT = 2048
U_W_US = 1.0          # u(w): δ_sw 1 µs (CP2a) ⊕ phân giải sum_on/n (≤ 1 µs/n, bỏ qua)
X2 = ["main_x2.000_D25", "main_x2.000_D10"]
XGE2 = ["main_x2.000_D10", "main_x2.000_D25", "main_x3.000_D10", "main_x3.000_D25", "main_x4.405_D25"]
FLOOR_XGE2 = ["main_x2.000_D10", "main_x2.000_D25", "main_x3.000_D25"]
D25_FLOOR = ["main_x2.000_D25", "main_x0.200_D25", "main_x3.000_D25"]


def dcdc_a():
    d = json.load(open(L.ROOT / "P2/rig_char_20261204/dcdc_check.json", encoding="utf-8"))
    return float(np.mean([(x["V_off"] - x["V_on"]) / x["V_on"] for x in d]))


def var_theta(r, kappa=0.5, shape=None, dw=0.0, arr=False):
    w0 = r.w
    r.w = w0 + dw
    try:
        a = r.alpha_theta(kappa=kappa, shape=shape, n_theta=NT)
    finally:
        r.w = w0
    return a if arr else float(np.var(a))


def run_features(r, prm, a_dcdc, full=True):
    """Đặc trưng một run với bộ tham số prm = dict(L, k, a_eff, L_b2)."""
    Lh, kh, ae, Lb = prm["L"], prm["k"], prm["a_eff"], prm["L_b2"]
    tau = L.TAU_SRC_US
    o = dict(pid=r.pid, run=r.run, alpha=r.alpha)
    ad = r.alpha_det(Lh, kh)
    o["alpha_det"] = ad
    o["e"] = r.alpha - ad
    o["s_eff"] = r.alpha_det(Lb, kh, (ae, tau)) - r.alpha_det(Lb, kh)
    o["e_eff"] = r.alpha - r.alpha_det(Lb, kh, (ae, tau))
    o["var_k"] = var_theta(r, kh)
    o["var_comb"] = var_theta(r, kh, (ae, tau))
    o["var_sh_eff"] = var_theta(r, 0.5, (ae, tau))
    if not full:
        return o
    o["e_default"] = r.alpha - r.alpha_det(L.LAT_HOST, 0.5)
    o["s_dcdc"] = r.alpha_det(Lh, kh, (a_dcdc, tau)) - ad
    o["d_raw"] = r.alpha_det(Lh, kh, raw=True) - ad
    at = var_theta(r, 0.5, arr=True)
    o["alpha_theta0"] = at
    o["var0"] = float(np.var(at))
    o["var_kp"] = var_theta(r, kh * 1.005)
    o["var_km"] = var_theta(r, kh * 0.995)
    o["var_wp"] = var_theta(r, 0.5, dw=+10.0)
    o["var_wm"] = var_theta(r, 0.5, dw=-10.0)
    o["var_sh_dcdc"] = var_theta(r, 0.5, (a_dcdc, tau))
    # ---- H1: cửa sổ nằm trọn trong xung, bắt đầu ≥ 30 ms sau sườn lên ----
    s = r.starts(Lh)
    e = s + kh * r.Tr
    j = np.floor((s - r.t0) / r.P)
    rise = r.t0 + j * r.P
    inside = r.sel & (j >= 0) & (j < r.n) & (s >= rise + 30000) & (e <= rise + r.w)
    o["n_inside"] = int(inside.sum())
    if inside.sum() >= 3:
        o["J"] = float(np.median(r.I[inside]) / r.I_plat - 1)
        o["J_mean"] = float(np.mean(r.I[inside]) / r.I_plat - 1)
        tt = (s[inside] - r.t0) / 60e6
        o["J_trend_per_min"] = float(np.polyfit(tt, r.I[inside] / r.I_plat, 1)[0]) if np.ptp(tt) > 0 else float("nan")
    else:
        o["J"] = o["J_mean"] = o["J_trend_per_min"] = float("nan")
    pt = r.plat_tail
    o["n_plat_tail"] = int(pt.sum())
    o["plat_tail_rel"] = float(np.mean(r.I[pt]) / r.I_plat - 1) if pt.any() else float("nan")
    o["plat_tail_codes"] = sorted(set(int(x) for x in r.raw_sh[pt]))
    # ---- H2 ----
    ov = r.overlaps(Lh, kh)
    s_w = r.S(e + 3000) - r.S(s - 3000)                 # nới 3 ms hai đầu
    off_win = r.sel & (s_w == 0)
    pre_off = (r.t < r.t0 - 0.3e6) & (r.raw_sh <= 0)
    codes = np.concatenate([r.raw_sh[off_win], r.raw_sh[pre_off]])
    o["n_offwin"] = int(codes.size)
    o["frac_off_ne_m1"] = float(np.mean(codes != -1)) if codes.size else float("nan")
    part = r.sel & (ov > 0) & (ov < kh * r.Tr)
    o["N_part"] = int(part.sum())
    o["N_sel"] = int(r.sel.sum())
    o["c_i"] = float(r.Tr * part.sum() / ((r.I_plat - r.I_off) * r.n * r.w))   # 1/mA
    o["h_reg"] = float(r.Tr * part.sum() / (r.n * r.w))
    o["I_plat"] = r.I_plat
    o["theta"] = float(np.mod(s[r.sel][0] - r.t0, r.Tr) / r.Tr)
    row = r.row
    tp = [L.f(x) for x in str(row["T_plat_C"]).split(";") if x]
    ttr = [L.f(x) for x in str(row["T_train_C"]).split(";") if x]
    o["dT"] = float(np.mean(ttr) - np.mean(tp)) if tp and ttr else float("nan")
    o["T"] = float(np.mean(ttr)) if ttr else float("nan")
    o["Vbus"] = L.f(row["Vbus_plat_V"])
    o["sd_pred_run"] = r.sd_pred_run
    # ---- H4 (c): cửa sổ chứa đúng một sườn lên, không chứa sườn xuống ----
    jr = np.floor((e - r.t0) / r.P)
    rise_e = r.t0 + jr * r.P
    has_rise = (rise_e > s) & (rise_e < e) & (jr >= 0) & (jr < r.n)
    fall_prev = r.t0 + (jr - 1) * r.P + r.w
    one = r.sel & has_rise & (rise_e + r.w > e) & ~((fall_prev > s) & (fall_prev < e) & (jr - 1 >= 0))
    resid = r.I - r.I_pred(Lh, kh)
    o["edge_u"] = (e[one] - rise_e[one]) / 1000.0
    o["edge_res_norm"] = resid[one] / ((r.I_plat - r.I_off) * tau / (kh * r.Tr))
    return o


def cell_x(r):
    return r.w / (r.Tr / 2)


def chi_band(df):
    return math.sqrt(stats.chi2.ppf(0.025, df) / df), math.sqrt(stats.chi2.ppf(0.975, df) / df)


def demean_reg(x, y, groups):
    x, y = np.asarray(x, float), np.asarray(y, float)
    g = np.asarray(groups)
    xd, yd = x.copy(), y.copy()
    for u in set(groups):
        m = g == u
        xd[m] -= x[m].mean(); yd[m] -= y[m].mean()
    ok = np.isfinite(xd) & np.isfinite(yd)
    xd, yd = xd[ok], yd[ok]
    if xd.size < 4 or np.ptp(xd) == 0:
        return dict(n=int(xd.size))
    b = float(np.sum(xd * yd) / np.sum(xd * xd))
    res = yd - b * xd
    dof = xd.size - 1 - len(set(groups))
    se = math.sqrt(np.sum(res ** 2) / max(dof, 1) / np.sum(xd * xd))
    tq = stats.t.ppf(0.975, max(dof, 1))
    r2 = 1 - np.sum(res ** 2) / np.sum(yd ** 2)
    return dict(n=int(xd.size), slope=b, ci95=[b - tq * se, b + tq * se], R2=float(r2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--cache", default=str(Path.home() / "AppData/Local/Temp/claude/s/679925926940/scratchpad/p2c_runs.pkl"))
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    runs = L.load_all(a.cache)
    g = L.grid()
    e1 = L.e1_numbers()["cells"]
    a_d = dcdc_a()
    r0 = {h: json.load(open(L.ROOT / "P2/p2c" / ("r0%s.json" % h), encoding="utf-8")) for h in ("", "_A", "_B")}

    def prm(h):
        return dict(L=r0[h]["R0b"]["L_hat_us"], k=r0[h]["R0b"]["kappa_hat"], a_eff=r0[h]["H4_b2"]["a_eff"], L_b2=r0[h]["H4_b2"]["L_us"])

    P0 = prm("")
    import multiprocessing as mp
    with mp.Pool(a.procs) as pool:
        feats = pool.starmap(run_features, [(r, P0, a_d) for r in runs], chunksize=8)
    byc = {}
    for r, ft in zip(runs, feats):
        byc.setdefault(r.pid, []).append((r, ft))
    out = dict(label="khám phá, hậu nghiệm", seed=a.seed, a_dcdc=a_d, tau_us=L.TAU_SRC_US, params=P0,
               params_A=prm("_A"), params_B=prm("_B"), R0=r0[""])

    # ---------- bảng ô ----------
    cells = {}
    for pid, lst in byc.items():
        al = np.array([ft["alpha"] for _, ft in lst])
        sdn = float(g[pid]["sd_noise"])
        c = dict(pid=pid, x=float(np.median([cell_x(r) for r, _ in lst])), D=float(g[pid]["D_actual_pct"]) / 100,
                 floor_cell=pid in L.FLOOR_CELLS, sd_noise=sdn, sd_obs=float(np.std(al, ddof=1)),
                 sd_pred=float(e1[pid]["sd_pred"]), ratio_e1=float(e1[pid]["ratio"]), lo=float(g[pid]["lo_accept"]), hi=float(g[pid]["hi_accept"]),
                 mean_alpha=float(al.mean()), se_alpha=float(al.std(ddof=1) / math.sqrt(al.size)))
        c["F"] = c["sd_obs"] ** 2 - c["sd_pred"] ** 2
        m = lambda k: float(np.mean([ft[k] for _, ft in lst]))
        c["var0"] = m("var0"); c["var_host"] = float(np.mean([ft["sd_pred_run"] ** 2 for _, ft in lst]))
        c["sd_e"] = float(np.std([ft["e"] for _, ft in lst], ddof=1))
        c["sd_e_default"] = float(np.std([ft["e_default"] for _, ft in lst], ddof=1))
        c["sd_e_eff"] = float(np.std([ft["e_eff"] for _, ft in lst], ddof=1))
        c["mean_e"] = float(np.mean([ft["e"] for _, ft in lst])); c["se_e"] = c["sd_e"] / math.sqrt(len(lst))
        c["corr_alpha_det"] = float(np.corrcoef(al, [ft["alpha_det"] for _, ft in lst])[0, 1]) if np.std([ft["alpha_det"] for _, ft in lst]) > 0 else float("nan")
        # H1
        J = np.array([ft["J"] for _, ft in lst])
        c["n_inside_med"] = float(np.median([ft["n_inside"] for _, ft in lst]))
        c["V_H1"] = float(np.nanvar(J, ddof=1)) if np.sum(np.isfinite(J)) >= 5 else None
        c["J_mean"] = float(np.nanmean(J)) if np.isfinite(J).any() else None
        c["J_trend_med_per_min"] = float(np.nanmedian([ft["J_trend_per_min"] for _, ft in lst])) if np.isfinite(J).any() else None
        c["plat_tail_rel_mean"] = float(np.nanmean([ft["plat_tail_rel"] for _, ft in lst]))
        c["plat_tail_rel_sd"] = float(np.nanstd([ft["plat_tail_rel"] for _, ft in lst], ddof=1))
        c["plat_tail_ncodes_max"] = int(max(len(ft["plat_tail_codes"]) for _, ft in lst))
        # H2
        c["frac_off_ne_m1"] = float(np.nanmean([ft["frac_off_ne_m1"] for _, ft in lst]))
        c["c_mean"] = m("c_i"); c["h_reg"] = m("h_reg")
        c["V_H2_bound"] = (c["c_mean"] * L.LSB_MA / math.sqrt(12)) ** 2
        c["V_H2b_bound"] = (L.LSB_MA / math.sqrt(12) / np.mean([ft["I_plat"] for _, ft in lst])) ** 2
        # H3
        c["V_H3_kappa"] = m("var_k") - c["var0"]
        c["V_H3_raw"] = float(np.var([ft["d_raw"] for _, ft in lst], ddof=1))
        sd0 = math.sqrt(max(c["var0"], 0))
        c["dSD_dlnTc"] = (math.sqrt(m("var_kp")) - math.sqrt(m("var_km"))) / (2 * math.log(1.005))
        c["dSD_dw_per_us"] = (math.sqrt(m("var_wp")) - math.sqrt(m("var_wm"))) / 20.0
        c["V_H3_w"] = (c["dSD_dw_per_us"] * U_W_US) ** 2 + 2 * sd0 * abs(c["dSD_dw_per_us"] * U_W_US)
        c["V_H3"] = max(0.0, c["V_H3_kappa"]) + c["V_H3_raw"] + c["V_H3_w"]
        # H4
        c["V_H4_dcdc"] = m("var_sh_dcdc") - c["var0"]
        c["V_H4_eff"] = m("var_sh_eff") - c["var0"]
        c["V_comb_H3H4"] = m("var_comb") - c["var0"]
        c["g"] = float(np.mean([L.TAU_SRC_US / r.w * (1 - math.exp(-r.w / L.TAU_SRC_US)) for r, _ in lst]))
        cells[pid] = c

    # sanity: var0 so với var_host (sd_pred_m2_run² của host)
    out["check_var0_vs_host"] = dict(max_rel=float(max(abs(math.sqrt(c["var0"]) - math.sqrt(c["var_host"])) / max(math.sqrt(c["var_host"]), 1e-6) for c in cells.values())))

    FL = [cells[p] for p in L.FLOOR_CELLS]
    expl = lambda key: {c["pid"]: (None if c.get(key) is None else c[key] / c["F"]) for c in FL}
    tot = lambda key: float(sum(max(c[key], 0) for c in FL if c.get(key) is not None) / sum(c["F"] for c in FL))

    # ---------- H1 ----------
    sub = [(r, ft) for r, ft in zip(runs, feats) if r.pid in XGE2]
    h1_reg = demean_reg([ft["J"] for _, ft in sub], [ft["e"] for _, ft in sub], [r.pid for r, _ in sub])
    flr = [(r, ft) for r, ft in zip(runs, feats) if r.pid in L.FLOOR_CELLS]
    corrs = {}
    for k in ("dT", "T", "Vbus", "I_plat", "run"):
        xs = [ft[k] if k != "run" else r.run for r, ft in flr]
        rr = demean_reg(xs, [ft["e"] for _, ft in flr], [r.pid for r, _ in flr])
        corrs[k] = dict(R2=rr.get("R2"), slope=rr.get("slope"), ci95=rr.get("ci95"))
    h1_small = all(cells[p]["V_H1"] is not None and cells[p]["V_H1"] < 0.25 * cells[p]["F"] for p in FLOOR_XGE2)
    h1_reg_bad = ("ci95" not in h1_reg) or not (h1_reg["ci95"][0] <= 1 <= h1_reg["ci95"][1]) or h1_reg["R2"] < 0.25
    out["H1"] = dict(reg_e_on_J_xge2=h1_reg, corr_floor_cells=corrs, explained={p: (cells[p]["V_H1"] / cells[p]["F"] if cells[p]["V_H1"] is not None else None) for p in L.FLOOR_CELLS},
                     J_by_cell={p: dict(J_mean=cells[p]["J_mean"], sd_J=(math.sqrt(cells[p]["V_H1"]) if cells[p]["V_H1"] is not None else None),
                                        trend_per_min=cells[p]["J_trend_med_per_min"], n_inside_med=cells[p]["n_inside_med"]) for p in XGE2},
                     plat_tail={p: dict(mean=cells[p]["plat_tail_rel_mean"], sd=cells[p]["plat_tail_rel_sd"], max_distinct_codes=cells[p]["plat_tail_ncodes_max"]) for p in L.FLOOR_CELLS},
                     refuted=bool(h1_small and h1_reg_bad))
    # ---------- H2 ----------
    fD = lambda p: math.sqrt(max(cells[p]["F"], 0))
    d05 = [fD(p) for p in L.FLOOR_CELLS if cells[p]["D"] < 0.07]
    d25 = [fD(p) for p in L.FLOOR_CELLS if cells[p]["D"] > 0.2]
    ratio_d = (np.median(d05) / np.median(d25)) if d05 and d25 else float("nan")
    h2_bound_small = all(cells[p]["V_H2_bound"] < 0.25 * cells[p]["F"] for p in D25_FLOOR)
    out["H2"] = dict(frac_off_codes_ne_m1_all=float(np.nanmean([ft["frac_off_ne_m1"] for ft in feats])),
                     bound_explained={p: cells[p]["V_H2_bound"] / cells[p]["F"] for p in L.FLOOR_CELLS},
                     H2b_bound_explained={p: cells[p]["V_H2b_bound"] / cells[p]["F"] for p in L.FLOOR_CELLS},
                     floor_sd_by_D={p: dict(D=cells[p]["D"], sqrtF=fD(p)) for p in L.FLOOR_CELLS},
                     ratio_floor_D05_over_D25=float(ratio_d), refuted=bool(h2_bound_small and ratio_d < 2))
    # ---------- H3 ----------
    out["H3"] = dict(L_hat_us=P0["L"], kappa_hat=P0["k"], kappa_ci95=r0[""]["R0b"]["kappa_ci95"], L_ci95=r0[""]["R0b"]["L_ci95"],
                     per_cell={p: dict(V_H3=cells[p]["V_H3"], explained=cells[p]["V_H3"] / cells[p]["F"], V_kappa=cells[p]["V_H3_kappa"],
                                       V_raw=cells[p]["V_H3_raw"], V_w=cells[p]["V_H3_w"], dSD_dlnTc=cells[p]["dSD_dlnTc"],
                                       dSD_dw_per_us=cells[p]["dSD_dw_per_us"]) for p in L.FLOOR_CELLS},
                     refuted=bool(all(cells[p]["V_H3"] < 0.25 * cells[p]["F"] for p in L.FLOOR_CELLS)))
    # ---------- H4 ----------
    ctrl = [c for c in cells.values() if not c["floor_cell"]]
    def wls(ykey, sekey):
        X = np.array([[1.0, c["g"], c["h_reg"]] for c in ctrl])
        y = np.array([c[ykey] for c in ctrl]); wv = 1 / np.array([c[sekey] for c in ctrl]) ** 2
        W = np.diag(wv)
        cov = np.linalg.inv(X.T @ W @ X)
        b = cov @ X.T @ W @ y
        chi2 = float(np.sum(wv * (y - X @ b) ** 2)); dof = len(y) - 3
        se = np.sqrt(np.diag(cov) * max(chi2 / dof, 1.0))
        return dict(beta0=float(b[0]), A_a_eff=float(b[1]), B_offset_rel=float(b[2]),
                    ci95_A=[float(b[1] - 1.96 * se[1]), float(b[1] + 1.96 * se[1])],
                    ci95_B=[float(b[2] - 1.96 * se[2]), float(b[2] + 1.96 * se[2])], chi2_dof=chi2 / dof)
    b1 = wls("mean_alpha", "se_alpha")
    b1e = wls("mean_e", "se_e")        # bổ sung (DEVIATION P2C-3): dùng phần dư e để bỏ nhiễu pha
    x2r = [(r, ft) for r, ft in zip(runs, feats) if r.pid in X2]
    reg_s_eff = demean_reg([ft["s_eff"] for _, ft in x2r], [ft["e"] for _, ft in x2r], [r.pid for r, _ in x2r])
    reg_s_dcdc_floor = demean_reg([ft["s_dcdc"] for _, ft in flr], [ft["e"] for _, ft in flr], [r.pid for r, _ in flr])
    # V_H4 với a_eff (b1): thang bậc hai theo a (đạo hàm số: var(a) ≈ var0 + 2a·cov + a²·var1 — tính lại trực tiếp)
    a_b1 = max(b1["A_a_eff"], 0.0)
    vb1 = {}
    for p in X2 + [q for q in L.FLOOR_CELLS if q not in X2]:
        vb1[p] = float(np.mean([var_theta(r, 0.5, (a_b1, L.TAU_SRC_US)) for r, _ in byc[p]]) - cells[p]["var0"])
    edges_u = np.concatenate([ft["edge_u"] for ft in feats]); edges_r = np.concatenate([ft["edge_res_norm"] for ft in feats])
    bins = np.arange(0, 70, 2.0)
    bm = [float(np.mean(edges_r[(edges_u >= b) & (edges_u < b + 2)])) if np.any((edges_u >= b) & (edges_u < b + 2)) else float("nan") for b in bins]
    bn = [int(np.sum((edges_u >= b) & (edges_u < b + 2))) for b in bins]
    ok = np.isfinite(bm)
    Xc = np.vstack([np.ones(ok.sum()), 1 - np.exp(-(bins[ok] + 1) * 1000 / L.TAU_SRC_US)]).T
    cc = np.linalg.lstsq(Xc, np.array(bm)[ok], rcond=None)[0]
    h4_ref_b2 = all(cells[p]["V_H4_eff"] < 0.25 * cells[p]["F"] for p in X2) or ("ci95" in reg_s_eff and not (reg_s_eff["ci95"][0] <= 1 <= reg_s_eff["ci95"][1]))
    h4_ref_b1 = all(vb1[p] < 0.25 * cells[p]["F"] for p in X2)
    out["H4"] = dict(a_dcdc=a_d, explained_dcdc={p: cells[p]["V_H4_dcdc"] / cells[p]["F"] for p in L.FLOOR_CELLS},
                     b1_mean_alpha=b1, b1_mean_e=b1e, b2=r0[""]["H4_b2"],
                     explained_b2={p: cells[p]["V_H4_eff"] / cells[p]["F"] for p in L.FLOOR_CELLS},
                     explained_b1={p: vb1[p] / cells[p]["F"] for p in L.FLOOR_CELLS},
                     reg_e_on_s_eff_x2=reg_s_eff, reg_e_on_s_dcdc_floor=reg_s_dcdc_floor,
                     edge_curve=dict(bins_ms=bins.tolist(), mean_norm_resid=bm, n=bn, fit_const=float(cc[0]), fit_a=float(cc[1])),
                     refuted_b2=bool(h4_ref_b2), refuted_b1=bool(h4_ref_b1))

    # ---------- ba ô lẻ + xác suất trượt oan ----------
    def mc_ratio(pid, nsim):
        lst = byc[pid]
        ats = [ft["alpha_theta0"] for _, ft in lst]
        sdn = cells[pid]["sd_noise"]
        sims = np.empty(nsim)
        for s in range(nsim):
            v = np.array([ats[i][rng.integers(0, NT)] for i in range(30)]) + rng.normal(0, sdn, 30)
            sims[s] = np.std(v, ddof=1) / cells[pid]["sd_pred"]
        return sims
    pff = {}
    for p, c in cells.items():
        if c["floor_cell"]:
            continue
        sims = mc_ratio(p, 20000 if p in L.ODD_CELLS else 4000)
        pff[p] = float(np.mean((sims < c["lo"]) | (sims > c["hi"])))
        if p in L.ODD_CELLS:
            obs = c["ratio_e1"]
            c["p_dir"] = float(np.mean(sims >= obs)) if obs > 1 else float(np.mean(sims <= obs))
    pv = np.array(list(pff.values()))
    # P(>= 3 trượt) — Poisson-binomial
    dist = np.zeros(len(pv) + 1); dist[0] = 1
    for p in pv:
        dist[1:] = dist[1:] * (1 - p) + dist[:-1] * p; dist[0] *= (1 - p)
    lk = byc["locked_x0.20_D10"]
    th = np.array([ft["theta"] for _, ft in lk]) * 2 * math.pi
    Rbar = abs(np.mean(np.exp(1j * th))); nR = len(th)
    p_ray = math.exp(math.sqrt(1 + 4 * nR + 4 * (nR ** 2 - (nR * Rbar) ** 2)) - (1 + 2 * nR))
    adet = np.array([ft["alpha_det"] for _, ft in lk]); al = np.array([ft["alpha"] for _, ft in lk])
    odd = {}
    for p in L.ODD_CELLS:
        c = cells[p]
        odd[p] = dict(ratio=c["ratio_e1"], band=[c["lo"], c["hi"]], p_dir=c.get("p_dir"),
                      ratio_with_floor_b2=math.sqrt(c["sd_obs"] ** 2 / (c["sd_pred"] ** 2 + max(c["V_comb_H3H4"], 0))),
                      sd_e=c["sd_e"], sd_obs=c["sd_obs"], corr_alpha_det=c["corr_alpha_det"])
    odd["locked_x0.20_D10"].update(rayleigh_R=float(Rbar), rayleigh_p=float(min(1, p_ray)), mean_alpha=float(al.mean()),
                                   mean_alpha_det_observed_theta=float(adet.mean()),
                                   mean_alpha_theta_uniform=float(np.mean([np.mean(ft["alpha_theta0"]) for _, ft in lk])),
                                   theta_deg=[round(float(x) * 180 / math.pi, 1) for x in th])
    out["odd_cells"] = odd
    out["false_fail"] = dict(per_cell=pff, expected=float(pv.sum()), p_ge3=float(dist[3:].sum()), p_ge_observed=float(dist[3:].sum()))

    # ---------- mô hình gộp ----------
    keep = dict(H1=not out["H1"]["refuted"], H2=not out["H2"]["refuted"], H3=not out["H3"]["refuted"], H4=not out["H4"]["refuted_b2"])
    VH1_pool = float(np.nanmean([cells[p]["V_H1"] for p in XGE2 if cells[p]["V_H1"] is not None])) if keep["H1"] else 0.0
    for c in cells.values():
        add = 0.0
        if keep["H3"] and keep["H4"]:
            add += c["V_comb_H3H4"]
        elif keep["H4"]:
            add += c["V_H4_eff"]
        elif keep["H3"]:
            add += max(0.0, c["V_H3_kappa"])
        add += VH1_pool
        if keep["H2"]:
            add += c["V_H2_bound"]
        c["sd_pred_new"] = math.sqrt(max(c["sd_pred"] ** 2 + add, 1e-30))
        c["ratio_new"] = c["sd_obs"] / c["sd_pred_new"]
        c["in_band_new"] = bool(c["lo"] <= c["ratio_new"] <= c["hi"])
    out["combined"] = dict(kept=keep, V_H1_pool=VH1_pool,
                           floor_cells={p: dict(ratio_e1=cells[p]["ratio_e1"], ratio_new=cells[p]["ratio_new"], band=[cells[p]["lo"], cells[p]["hi"]],
                                                in_band=cells[p]["in_band_new"], explained=(cells[p]["sd_pred_new"] ** 2 - cells[p]["sd_pred"] ** 2) / cells[p]["F"]) for p in L.FLOOR_CELLS},
                           n_floor_in_band=sum(cells[p]["in_band_new"] for p in L.FLOOR_CELLS),
                           n_all_out_of_band=sum(not c["in_band_new"] for c in cells.values()),
                           explained_total=float(sum(c["sd_pred_new"] ** 2 - c["sd_pred"] ** 2 for c in FL) / sum(c["F"] for c in FL)),
                           note="hậu nghiệm; không chấm lại E1")
    # ---------- tổng giải thích từng giả thuyết ----------
    out["explained_total"] = dict(H1=(float(sum(cells[p]["V_H1"] for p in FLOOR_XGE2) / sum(cells[p]["F"] for p in FLOOR_XGE2)) if all(cells[p]["V_H1"] is not None for p in FLOOR_XGE2) else None),
                                  H1_scope="3 ô vùng nền có x ≥ 2", H2_bound=tot("V_H2_bound"), H2b_bound=tot("V_H2b_bound"), H3=tot("V_H3"),
                                  H4_dcdc=tot("V_H4_dcdc"), H4_b2=tot("V_H4_eff"), H4_b1=float(sum(max(vb1[p], 0) for p in L.FLOOR_CELLS) / sum(c["F"] for c in FL)))

    # ---------- kiểm chéo hai nửa ----------
    half = {}
    lo14, hi14 = chi_band(14)
    for fit_h, pred_h, rs in (("_A", "B", lambda k: k > 15), ("_B", "A", lambda k: k <= 15)):
        Pf = prm(fit_h)
        res = {}
        # V_H1 từ nửa fit (chỉ khi H1 được giữ)
        vh1 = 0.0
        if keep["H1"]:
            vh1 = float(np.nanmean([np.nanvar([ft["J"] for r, ft in byc[p] if not rs(r.run)], ddof=1) for p in XGE2]))
        Fh = []
        for p in L.FLOOR_CELLS:
            fit_runs = [(r, ft) for r, ft in byc[p] if not rs(r.run)]
            alf = np.array([ft["alpha"] for _, ft in fit_runs])
            sdp_f = math.sqrt(np.mean([ft["sd_pred_run"] ** 2 for _, ft in fit_runs]) + cells[p]["sd_noise"] ** 2)
            Fh.append(np.std(alf, ddof=1) ** 2 - sdp_f ** 2)
        c_bench = math.sqrt(max(float(np.median(Fh)), 0))
        for p in L.FLOOR_CELLS:
            pr = [(r, ft) for r, ft in byc[p] if rs(r.run)]
            al = np.array([ft["alpha"] for _, ft in pr])
            v_host = float(np.mean([ft["sd_pred_run"] ** 2 for _, ft in pr]))
            add = 0.0
            if keep["H4"] or keep["H3"]:
                k_ = Pf["k"] if keep["H3"] else 0.5
                sh = (Pf["a_eff"], L.TAU_SRC_US) if keep["H4"] else None
                add = float(np.mean([var_theta(r, k_, sh) for r, _ in pr]) - np.mean([ft["var0"] for _, ft in pr]))
            sdp = math.sqrt(v_host + cells[p]["sd_noise"] ** 2 + max(add, 0) + vh1)
            sdb = math.sqrt(v_host + cells[p]["sd_noise"] ** 2 + c_bench ** 2)
            sdo = float(np.std(al, ddof=1))
            res[p] = dict(sd_obs=sdo, sd_pred_mech=sdp, ratio_mech=sdo / sdp, in_band_mech=bool(lo14 <= sdo / sdp <= hi14),
                          sd_pred_const=sdb, ratio_const=sdo / sdb, in_band_const=bool(lo14 <= sdo / sdb <= hi14),
                          ratio_host=sdo / math.sqrt(v_host + cells[p]["sd_noise"] ** 2))
        half["fit%s_predict_%s" % (fit_h, pred_h)] = dict(params=Pf, c_bench=c_bench, band14=[lo14, hi14], cells=res,
                                                          n_in_band_mech=sum(v["in_band_mech"] for v in res.values()),
                                                          n_in_band_const=sum(v["in_band_const"] for v in res.values()),
                                                          n_in_band_host=sum(lo14 <= v["ratio_host"] <= hi14 for v in res.values()))
    out["halves"] = half
    out["cells"] = {p: {k: v for k, v in c.items()} for p, c in cells.items()}
    (L.ROOT / "P2/numbers_p2c.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")
    figs(cells, out)
    print("xong; numbers_p2c.json")


def figs(cells, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = L.ROOT / "P2/p2c"
    cs = list(cells.values())
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
    for ax, key, ttl in ((axs[0], "sd_pred", "Model 2 (E1)"), (axs[1], "sd_pred_new", "Model 2 + nền gộp (hậu nghiệm)")):
        for c in cs:
            ok = c["lo"] <= c["sd_obs"] / c[key] <= c["hi"]
            ax.plot(c[key], c["sd_obs"], "o" if not c["floor_cell"] else "s", color="#1f6feb" if ok else "#d1242f", ms=5)
        lim = [1e-4, 1.5]
        ax.plot(lim, lim, "k-", lw=0.7); ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
        ax.set_xlabel(key); ax.set_title(ttl + " — HẬU NGHIỆM", fontsize=9)
    axs[0].set_ylabel("SD_obs"); fig.tight_layout(); fig.savefig(d / "fig_p2c_sd_before_after.png", dpi=150); plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4))
    for c in cs:
        if c["floor_cell"]:
            v = math.sqrt(max(c["F"], 0))
            axs[0].plot(c["D"], v, "s", color="#d1242f"); axs[1].plot(c["x"], v, "s", color="#d1242f")
            axs[1].annotate(c["pid"].replace("main_", ""), (c["x"], v), fontsize=6)
    axs[0].set_xlabel("D"); axs[0].set_ylabel("√F (nền)"); axs[1].set_xlabel("x = w/T_c"); axs[1].set_xscale("log")
    for ax in axs:
        ax.set_title("nền theo D / theo x — HẬU NGHIỆM", fontsize=9)
    fig.tight_layout(); fig.savefig(d / "fig_p2c_floor_D_x.png", dpi=150); plt.close(fig)
    ec = out["H4"]["edge_curve"]
    fig, ax = plt.subplots(figsize=(6, 4))
    b = np.array(ec["bins_ms"]) + 1
    ax.plot(b, ec["mean_norm_resid"], "o-", ms=3, label="dư cửa sổ / (I·τ/T_c)")
    ax.plot(b, ec["fit_const"] + ec["fit_a"] * (1 - np.exp(-b * 1000 / L.TAU_SRC_US)), "k--", lw=0.8, label="c + a(1−e^{−u/τ}), a = %.3f" % ec["fit_a"])
    ax.axhline(0, color="k", lw=0.4); ax.set_xlabel("u = cuối cửa sổ − sườn lên (ms)"); ax.legend(fontsize=8)
    ax.set_title("Phần dư cấp cửa sổ quanh sườn lên — HẬU NGHIỆM", fontsize=9)
    fig.tight_layout(); fig.savefig(d / "fig_p2c_edge_residual.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
