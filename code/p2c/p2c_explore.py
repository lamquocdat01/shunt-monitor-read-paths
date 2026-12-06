#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P2C — phân tích MỞ RỘNG ngoài kế hoạch (P2C_DEVIATIONS P2C-7…P2C-11). Khám phá, hậu nghiệm.
 E-a  đường phần dư cấp cửa sổ quanh sườn lên VÀ sườn xuống, ở κ = 0,5;
 E-b  khớp đồng thời (L, κ, a, τ) cấp cửa sổ trên ô đối chứng (toàn bộ, nửa A, nửa B);
 E-c  ràng buộc κ từ SD của ba ô zero mong manh (null_x0.35_D05, null_x0.70_D10, main_x0.500_D10);
 E-d  mô hình thay thế M_alt = dạng xung (tham số E-b) + H1 (SD(J) gộp), κ = 0,5; dự đoán 39 ô + kiểm chéo hai nửa;
 E-e  sửa thống kê đuôi plateau (bỏ cửa sổ vắt qua lúc tắt plateau).
Ghi P2/p2c/explore.json, hình P2/p2c/fig_p2c_edges_rise_fall.png. Usage: python code/p2c/p2c_explore.py --seed 22"""
import argparse
import json
import math
import multiprocessing as mp
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p2c_lib as L  # noqa: E402
import p2c_hyp as H  # noqa: E402

LG = np.arange(-1500, 1500.1, 50.0)
KG = [0.4975, 0.49875, 0.5, 0.50125]
AG = np.round(np.arange(0.0, 0.1001, 0.01), 3)
TG = [2000.0, 3000.0, 4500.0, 6000.0, 9065.0, 13000.0]
COMBOS = [(k, a, t) for k in KG for a in AG for t in TG]


def run_sse(args):
    r, L0 = args
    y = r.I[r.sel]
    Ls = L0 + LG
    s = r.t_fit[r.sel][None, :] - Ls[:, None] - r.Tr
    out = np.empty((len(LG), len(COMBOS)))
    for j, (k, a, t) in enumerate(COMBOS):
        sh = None if a == 0 else (a, t)
        ov = r.S(s + k * r.Tr, sh) - r.S(s, sh)
        pred = r.I_off + (r.I_plat - r.I_off) * ov / (k * r.Tr)
        out[:, j] = np.sum((y[None, :] - pred) ** 2, axis=1)
    return out


def best(tab):
    i, j = np.unravel_index(np.argmin(tab), tab.shape)
    return int(i), int(j)


def edge_curves(r, Lh, k):
    s = r.starts(Lh); e = s + k * r.Tr
    resid = r.I - r.I_pred(Lh, k)
    norm = (r.I_plat - r.I_off) * L.TAU_SRC_US / (k * r.Tr)
    jr = np.floor((e - r.t0) / r.P); rise = r.t0 + jr * r.P
    fall = rise + r.w
    rise_in = (rise > s) & (rise < e) & (jr >= 0) & (jr < r.n)
    fall_in_same = (fall > s) & (fall < e)
    fprev = r.t0 + (jr - 1) * r.P + r.w
    fprev_in = (fprev > s) & (fprev < e) & (jr - 1 >= 0)
    one_rise = r.sel & rise_in & ~fall_in_same & ~fprev_in
    # sườn xuống: cửa sổ chứa sườn xuống của xung j, không chứa sườn lên nào
    jf = np.floor((s - r.t0) / r.P); f2 = r.t0 + jf * r.P + r.w; r2 = r.t0 + jf * r.P
    one_fall = r.sel & (f2 > s) & (f2 < e) & (jf >= 0) & (jf < r.n) & ~(r2 > s) & ~((r2 + r.P > s) & (r2 + r.P < e))
    return ((e[one_rise] - rise[one_rise]) / 1000, resid[one_rise] / norm,
            (f2[one_fall] - s[one_fall]) / 1000, resid[one_fall] / norm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--every", type=int, default=3)
    ap.add_argument("--cache", default=str(Path.home() / "AppData/Local/Temp/claude/s/679925926940/scratchpad/p2c_runs.pkl"))
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    runs = L.load_all(a.cache)
    num = json.load(open(L.ROOT / "P2/numbers_p2c.json", encoding="utf-8"))
    cells = num["cells"]
    L0 = num["params"]["L"]
    out = dict(label="MỞ RỘNG ngoài kế hoạch — khám phá, hậu nghiệm")

    # E-a
    ur, rr_, uf, rf = [], [], [], []
    for r in runs:
        a1, b1, a2, b2 = edge_curves(r, L0, 0.5)
        ur.append(a1); rr_.append(b1); uf.append(a2); rf.append(b2)
    ur, rr_, uf, rf = map(np.concatenate, (ur, rr_, uf, rf))
    bins = np.arange(0, 68, 2.0)
    mb = lambda u, v: [float(np.mean(v[(u >= b) & (u < b + 2)])) if np.any((u >= b) & (u < b + 2)) else None for b in bins]
    out["E_a"] = dict(L=L0, kappa=0.5, bins_ms=bins.tolist(), rise=mb(ur, rr_), fall=mb(uf, rf),
                      n_rise=int(ur.size), n_fall=int(uf.size), note="rise: u = cuối cửa sổ − sườn lên; fall: v = sườn xuống − đầu cửa sổ")

    # E-b
    ctrl = [r for r in runs if r.pid not in L.FLOOR_CELLS]
    sub = ctrl[::a.every]
    with mp.Pool(a.procs) as pool:
        tabs = np.array(pool.map(run_sse, [(r, L0) for r in sub], chunksize=4))
    runidx = np.array([r.run for r in sub])
    fits = {}
    for name, m in (("all", np.ones(len(sub), bool)), ("A", runidx <= 15), ("B", runidx > 15)):
        T = tabs[m].sum(axis=0)
        i, j = best(T)
        k, aa, tt = COMBOS[j]
        # khoảng 95 % bootstrap theo run
        bs = []
        idx = np.where(m)[0]
        for _ in range(100 if name == "all" else 0):
            ii = rng.choice(idx, idx.size)
            bs.append(COMBOS[best(tabs[ii].sum(axis=0))[1]])
        rect = T[:, [jj for jj, c in enumerate(COMBOS) if c[1] == 0.0 and c[0] == 0.5]].min()
        fits[name] = dict(L=float(L0 + LG[i]), kappa=k, a=float(aa), tau_us=tt, sse=float(T[i, j]), sse_rect_k05=float(rect),
                          n_runs=int(m.sum()), edge=bool(i in (0, len(LG) - 1) or aa in (AG[0], AG[-1]) or tt in (TG[0], TG[-1]) or k in (KG[0], KG[-1])),
                          boot=dict(kappa=[float(np.quantile([b[0] for b in bs], q)) for q in (0.025, 0.975)] if bs else None,
                                    a=[float(np.quantile([b[1] for b in bs], q)) for q in (0.025, 0.975)] if bs else None,
                                    tau=[float(np.quantile([b[2] for b in bs], q)) for q in (0.025, 0.975)] if bs else None))
    out["E_b"] = fits

    # E-c
    ec = {}
    for p in ("null_x0.35_D05", "null_x0.70_D10", "main_x0.500_D10"):
        rr = [r for r in runs if r.pid == p]
        ks = np.round(np.arange(0.4975, 0.50251, 0.00025), 5)
        sd = [math.sqrt(np.mean([H.var_theta(r, k) for r in rr[::2]]) + cells[p]["sd_noise"] ** 2) for k in ks]
        lo, hi = H.chi_band(29)
        okk = [float(k) for k, s_ in zip(ks, sd) if lo <= cells[p]["sd_obs"] / s_ <= hi]
        ec[p] = dict(kappa=ks.tolist(), sd_pred=sd, sd_obs=cells[p]["sd_obs"], kappa_consistent=[min(okk), max(okk)] if okk else None)
    out["E_c"] = ec

    # E-d: M_alt
    def m_alt_add(rr, prm, vh1):
        sh = (prm["a"], prm["tau_us"]) if prm["a"] > 0 else None
        return float(np.mean([H.var_theta(r, 0.5, sh) for r in rr]) - np.mean([H.var_theta(r, 0.5) for r in rr])) + vh1
    vh1 = num["combined"]["V_H1_pool"]
    pa = fits["all"]
    alt = {}
    for p, c in cells.items():
        rr = [r for r in runs if r.pid == p]
        add = m_alt_add(rr, pa, vh1)
        sdn = math.sqrt(max(c["sd_pred"] ** 2 + add, 1e-30))
        alt[p] = dict(ratio_e1=c["ratio_e1"], ratio_alt=c["sd_obs"] / sdn, band=[c["lo"], c["hi"]],
                      in_band=bool(c["lo"] <= c["sd_obs"] / sdn <= c["hi"]), floor_cell=c["floor_cell"],
                      explained=(add / c["F"]) if c["floor_cell"] and c["F"] > 0 else None)
    out["E_d"] = dict(params=pa, V_H1_pool=vh1, cells=alt, n_out_all=sum(not v["in_band"] for v in alt.values()),
                      n_floor_in_band=sum(v["in_band"] for p, v in alt.items() if v["floor_cell"]))
    lo14, hi14 = H.chi_band(14)
    halves = {}
    for fit_h, pred_h, inpred in (("A", "B", lambda k: k > 15), ("B", "A", lambda k: k <= 15)):
        pf = fits[fit_h]
        jv = []
        for p in H.XGE2:
            J = []
            for r in runs:
                if r.pid == p and not inpred(r.run):
                    f_ = H.run_features(r, dict(L=L0, k=0.5, a_eff=0.0, L_b2=L0), 0.0)
                    J.append(f_["J"])
            if np.sum(np.isfinite(J)) >= 5:
                jv.append(np.nanvar(J, ddof=1))
        vh1h = float(np.mean(jv))
        res = {}
        for p in L.FLOOR_CELLS:
            rr = [r for r in runs if r.pid == p and inpred(r.run)]
            al = np.array([r.alpha for r in rr])
            vh = float(np.mean([r.sd_pred_run ** 2 for r in rr]))
            add = m_alt_add(rr, pf, vh1h)
            sdo = float(np.std(al, ddof=1)); sdp = math.sqrt(vh + cells[p]["sd_noise"] ** 2 + max(add, 0))
            res[p] = dict(sd_obs=sdo, sd_pred_alt=sdp, ratio=sdo / sdp, in_band=bool(lo14 <= sdo / sdp <= hi14))
        halves["fit_%s_predict_%s" % (fit_h, pred_h)] = dict(params=pf, V_H1=vh1h, cells=res, n_in_band=sum(v["in_band"] for v in res.values()))
    out["E_d_halves"] = halves

    # E-e
    pt = {}
    for p in L.FLOOR_CELLS:
        v = []
        for r in runs:
            if r.pid != p:
                continue
            m = r.plat_tail & (r.raw_sh >= 0.98 * np.median(r.raw_sh[r.plat_tail]))
            v.append(np.mean(r.I[m]) / r.I_plat - 1)
        pt[p] = dict(mean=float(np.mean(v)), sd=float(np.std(v, ddof=1)))
    out["E_e_plat_tail"] = pt
    (L.ROOT / "P2/p2c/explore.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.5, 4))
    b = bins + 1
    ax.plot(b, [np.nan if x is None else x for x in out["E_a"]["rise"]], "o-", ms=3, label="sườn lên (u = cuối cửa sổ − sườn)")
    ax.plot(b, [np.nan if x is None else x for x in out["E_a"]["fall"]], "s-", ms=3, label="sườn xuống (v = sườn − đầu cửa sổ)")
    ax.axhline(0, color="k", lw=0.4); ax.set_xlabel("ms"); ax.set_ylabel("dư / (I·τ_src/T_c)"); ax.legend(fontsize=8)
    ax.set_title("Phần dư cấp cửa sổ, κ = 0,5 — NGOÀI KẾ HOẠCH, HẬU NGHIỆM", fontsize=9)
    fig.tight_layout(); fig.savefig(L.ROOT / "P2/p2c/fig_p2c_edges_rise_fall.png", dpi=150); plt.close(fig)
    print(json.dumps({k: out[k] for k in ("E_b", "E_c")}, indent=1)[:4000])
    print("E_d n_out_all", out["E_d"]["n_out_all"], "floor in band", out["E_d"]["n_floor_in_band"])
    for h, v in halves.items():
        print(h, v["n_in_band"], {p: round(x["ratio"], 3) for p, x in v["cells"].items()})


if __name__ == "__main__":
    main()
