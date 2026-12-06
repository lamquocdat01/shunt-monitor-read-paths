# -*- coding: utf-8 -*-
"""K1 lưới + công suất (đề tài 22, P2E).

Lưới 3 κ × 3 K, 30 run/ô. Hình học tính theo T_r ĐO của từng cấu hình (cùng w/T_r, P/T_r cho mọi κ):
  L (khoá, K ≈ 0):        w = 0,7 T_r, P = 4 T_r
  M (K ≈ 0,5):            w = 0,7 T_r, P = 4 T_r / (1 + 0,5/N), N = số cửa sổ trong train
  U (không khoá, K ≥ 7):  w = 0,3 T_r, P = 7,85 T_r
  n = round(60 s / P); w, gap làm tròn µs.
SD_pred = √(V_M2(κ̂) + SD_noise²); ô vào T2 khi SD_pred ≥ 0,0025 (sàn hiệu lực). Ô T1: L ở 0x3FFF và L ở 0x387F.
Công suất (MC, hình học danh định, 2000 lượt): κ dùng chung theo cấu hình (đều trên κ̂ ± √3 u_κ), δT_r mỗi run
N(0; 10,94 µs) 5 mức, θ đều, nhiễu Gauss; khoảng T2 = phân vị 2,5/97,5 % (2000 lượt riêng); T1 = cận dưới bootstrap
percentile 95 % (499 lượt) của R > 10. Giả thuyết: law (mô hình); law + nền 0,0015 (Gauss, mỗi run); H_indep (SD/√N);
H_flat (SD không đổi theo κ: ô κ ≠ 0,5 có SD của ô cùng K ở κ = 0,5).
Usage:
  python code/k1/k1_grid.py --design                       (T_r danh định; P2/K1_GRID_DESIGN.csv, P2/k1/power_design.json)
  python code/k1/k1_grid.py --finalize --tr-json P2/k1/tr_all.json --out-grid P2/K1_GRID.csv --out-json P2/k1/k1_bands.json
Thoát 3 nếu công suất không đạt (P(đạt|law) < 0,85 hoặc P(đạt|H) > 0,05)."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import k1_lib as L  # noqa: E402

TR_3FFF_NOM = 133281.12          # T_r đo đầu phiên mini-E1b 06-12
U_TR = 10.94
REPS = 30
SEED = 24
N_BAND = N_POW = 2000
FLOOR_ROBUST = 0.0015
DTR = U_TR * np.array([-1.2815516, -0.5244005, 0.0, 0.5244005, 1.2815516])


def tr_nominal():
    t128 = TR_3FFF_NOM / 2
    return {"0x3FFF": TR_3FFF_NOM, "0x3FEF": t128 * (17020 + 68100) / 68100, "0x387F": t128 * (68100 + 84) / 68100}


def geometry(cfg, Tr):
    out = []
    for lab in ("L", "M", "U"):
        if lab == "U":
            x, poT = 0.3, 7.85
        else:
            x, poT = 0.7, 4.0
        P = poT * Tr
        n = int(round(60e6 / P))
        if lab == "M":
            for _ in range(3):
                N = ((n - 1) * P + x * Tr) / Tr
                P = 4 * Tr / (1 + 0.5 / N)
                n = int(round(60e6 / P))
        w_us = int(round(x * Tr))
        gap_us = int(round(P - w_us))
        out.append(dict(point_id="k1_%s_%s" % (cfg[2:], lab), cfg=cfg, klass=lab, w_us=w_us, gap_us=gap_us, P_us=w_us + gap_us,
                        n_pulses=n, Tr_us=Tr))
    return out


def build(tr, kap):
    cells = []
    for cfg in L.CFGS:
        k, uk = kap[cfg]
        for g in geometry(cfg, tr[cfg]):
            Tr, P, w, n = g["Tr_us"], float(g["P_us"]), float(g["w_us"]), g["n_pulses"]
            sdn = L.sd_noise(n, P, w, Tr, k, L.SIGMA_UV[cfg])
            V = L.var_ideal(Tr, k, P, w, n)
            g.update(kappa=k, u_kappa=uk, sd_M2=math.sqrt(V), sd_noise=sdn, sd_pred=math.sqrt(V + sdn ** 2),
                     sd_indep=L.sd_indep(Tr, k, P, w, n, sdn), K=L.beat_K(Tr, P, w, k * Tr, n),
                     w_ms=w / 1000.0, D_actual_pct=100.0 * w / P, runs=REPS)
            cells.append(g)
    for g in cells:                                     # H_flat: SD của ô cùng K ở κ = 0,5
        ref = [c for c in cells if c["cfg"] == "0x3FFF" and c["klass"] == g["klass"]][0]
        g["sd_flat"] = ref["sd_pred"]
        g["in_T2"] = bool(g["sd_pred"] >= L.FLOOR)
        g["T1_role"] = "num" if (g["cfg"] == "0x3FFF" and g["klass"] == "L") else ("den" if (g["cfg"] == "0x387F" and g["klass"] == "L") else "")
    return cells


def tables(g, n_th=512):
    """α(θ) cho 7 mức κ × 5 mức δT_r (hình học danh định)."""
    k, uk = g["kappa"], g["u_kappa"]
    ks = k + math.sqrt(3) * uk * np.linspace(-1, 1, 7)
    P, w, n = float(g["P_us"]), float(g["w_us"]), g["n_pulses"]
    tab = np.empty((7, 5, n_th))
    Vn = np.empty(5)
    for j, d in enumerate(DTR):
        Tr = g["Tr_us"] + d
        st = L.ideal_starts(Tr, P, w, n)
        for i, kk in enumerate(ks):
            tab[i, j] = L.alpha_theta(st, kk * Tr, Tr, 0.0, P, w, n, n_th)
        Vn[j] = float(np.var(tab[3, j]))
    return tab, Vn


def mc(cells, seed):
    rng = np.random.default_rng(seed)
    T = {g["point_id"]: tables(g) for g in cells}
    kidx_b = {cfg: rng.integers(0, 7, N_BAND) for cfg in L.CFGS}
    kidx_p = {cfg: rng.integers(0, 7, N_POW) for cfg in L.CFGS}

    def sim(g, kidx, floor=0.0):
        tab, Vn = T[g["point_id"]]
        Rn = kidx.size
        di = rng.integers(0, 5, (Rn, REPS))
        ti = rng.integers(0, tab.shape[2], (Rn, REPS))
        a = tab[kidx[:, None], di, ti] + rng.normal(0, g["sd_noise"], (Rn, REPS)) + (rng.normal(0, floor, (Rn, REPS)) if floor else 0)
        pred = np.sqrt(Vn[di].mean(axis=1) + g["sd_noise"] ** 2)
        return a, pred

    for g in cells:
        a, pred = sim(g, kidx_b[g["cfg"]])
        q = a.std(axis=1, ddof=1) / pred
        g["lo"], g["hi"] = float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))
    t2 = [g for g in cells if g["in_T2"]]
    num = [g for g in cells if g["T1_role"] == "num"][0]
    den = [g for g in cells if g["T1_role"] == "den"][0]
    k_allow = 1                                             # PREREG K1: T2 đạt khi ≤ 1 ô trượt (≥ 5/6)
    res = {}
    for hyp in ("law", "law_floor", "H_indep", "H_flat"):
        fails = np.zeros(N_POW, int)
        sims = {}
        for g in cells:
            a, pred = sim(g, kidx_p[g["cfg"]], FLOOR_ROBUST if hyp == "law_floor" else 0.0)
            sd = a.std(axis=1, ddof=1)
            if hyp in ("H_indep", "H_flat"):
                tgt = g["sd_indep"] if hyp == "H_indep" else g["sd_flat"]
                sd = sd / pred * tgt                       # giữ biến thiên lấy mẫu, đổi mức SD
                a = a / pred[:, None] * tgt
            sims[g["point_id"]] = (a, sd, pred)
            if g["in_T2"]:
                q = sd / pred
                fails += ((q < g["lo"]) | (q > g["hi"])).astype(int)
        an, sn, _ = sims[num["point_id"]]
        ad, sd_, _ = sims[den["point_id"]]
        R = sn / sd_
        lo95 = np.empty(N_POW)
        bi = rng.integers(0, REPS, (499, REPS))
        for r in range(N_POW):
            bn = an[r][bi].std(axis=1, ddof=1)
            bd = ad[r][bi].std(axis=1, ddof=1)
            lo95[r] = np.percentile(bn / bd, 2.5)
        pT1 = lo95 > 10.0
        pT2 = fails <= k_allow
        res[hyp] = dict(p_T1=float(pT1.mean()), p_T2=float(pT2.mean()), p_pass=float((pT1 & pT2).mean()),
                        mean_fails=float(fails.mean()), R_median=float(np.median(R)), R_lo95_median=float(np.median(lo95)))
    ok = res["law"]["p_pass"] >= 0.85 and res["H_indep"]["p_pass"] <= 0.05 and res["H_flat"]["p_pass"] <= 0.05
    return res, k_allow, ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", action="store_true")
    ap.add_argument("--finalize", action="store_true")
    ap.add_argument("--tr-json", default="")
    ap.add_argument("--out-grid", default="P2/K1_GRID.csv")
    ap.add_argument("--out-json", default="P2/k1/k1_bands.json")
    ap.add_argument("--seed", type=int, default=SEED)
    a = ap.parse_args()
    if a.finalize:
        tj = json.load(open(ROOT / a.tr_json if not Path(a.tr_json).is_absolute() else a.tr_json, encoding="utf-8"))
        tr = {c: tj[c]["Tr_us"] for c in L.CFGS}
        out_grid, out_json, label = ROOT / a.out_grid, ROOT / a.out_json, "finalize (T_r đo)"
    else:
        tr = tr_nominal()
        out_grid, out_json, label = ROOT / "P2/K1_GRID_DESIGN.csv", ROOT / "P2/k1/power_design.json", "design (T_r danh định)"
    kap = L.kappa_from_tr(tr)
    cells = build(tr, kap)
    res, k_allow, ok = mc(cells, a.seed)
    cols = ["point_id", "cfg", "klass", "w_ms", "D_actual_pct", "gap_us", "P_us", "n_pulses", "runs", "Tr_us", "kappa", "u_kappa", "K",
            "sd_M2", "sd_noise", "sd_pred", "sd_indep", "sd_flat", "in_T2", "T1_role", "lo", "hi"]
    out_grid.parent.mkdir(parents=True, exist_ok=True)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    with open(out_grid, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for g in cells:
            w.writerow({c: (round(g[c], 9) if isinstance(g[c], float) else g[c]) for c in cols})
    js = dict(label=label, seed=a.seed, Tr=tr, kappa={c: list(v) for c, v in kap.items()}, k_allow_T2=k_allow,
              n_T2=sum(1 for g in cells if g["in_T2"]), T1=dict(rule="cận dưới bootstrap 95 % của R = SD(L,0x3FFF)/SD(L,0x387F) > 10"),
              power=res, power_ok=ok, floor_robust=FLOOR_ROBUST)
    json.dump(js, open(out_json, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    for g in cells:
        print("%-12s κ=%.5f K=%7.2f n=%3d w=%6d gap=%7d SD_pred=%.5f SD_indep=%.5f SD_flat=%.5f T2=%s band=[%.3f,%.3f]" % (
            g["point_id"], g["kappa"], g["K"], g["n_pulses"], g["w_us"], g["gap_us"], g["sd_pred"], g["sd_indep"], g["sd_flat"],
            g["in_T2"], g["lo"], g["hi"]))
    print(json.dumps(res, ensure_ascii=False))
    print("POWER", "OK" if ok else "KHÔNG ĐẠT")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
