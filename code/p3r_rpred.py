#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""p3r_rpred.py — P3R (R2 câu 8): khoảng 95 % của R dự đoán = SD_sim(k1_3FFF_L)/SD_sim(k1_387F_L), 30 run mỗi ô,
cùng thủ tục MC của analyze_k1 (κ đều trên κ̂ ± √3 u_κ, θ đều, nhiễu Gauss), 10^5 lượt. Thêm vào P3/p3r_posthoc.json."""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import p3r_posthoc as PH  # noqa: E402


def sim_sd(c, n_sim, rng):
    T = c["T"]
    nr = T.shape[0]
    ki = rng.integers(0, 7, n_sim)
    ti = rng.integers(0, T.shape[2], (n_sim, nr))
    sim = T[np.arange(nr)[None, :], ki[:, None], ti] + rng.normal(0, math.sqrt(c["sdn"] ** 2 + c["un2"]), (n_sim, nr))
    return sim.std(axis=1, ddof=1)


def main():
    rng = np.random.default_rng(23)
    k1 = json.load(open(ROOT / "P2/numbers_k1.json", encoding="utf-8"))
    kap = {c: tuple(v) for c, v in k1["kappa"].items()}
    rows = list(csv.DictReader(open(ROOT / "P2/k1/grid/runs.csv", encoding="utf-8")))
    num = PH.k1_cell_tabs("k1_3FFF_L", "0x3FFF", kap, rows)
    den = PH.k1_cell_tabs("k1_387F_L", "0x387F", kap, rows)
    r = sim_sd(num, 100000, rng) / sim_sd(den, 100000, rng)
    out = dict(R_pred_point=num["sd_pred"] / den["sd_pred"], R_pred_ci95=[float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))],
               R_obs=k1["T1"]["R"], n_sim=100000)
    p = ROOT / "P3/p3r_posthoc.json"
    d = json.load(open(p, encoding="utf-8"))
    d["S4_R_pred"] = out
    json.dump(d, open(p, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(out)


if __name__ == "__main__":
    main()
