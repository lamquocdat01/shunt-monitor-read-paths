"""HẬU NGHIỆM (viết sau khi thấy kết quả mini-E1b, 06-12-2026, ngoài PREREG).

Mô tả, không phải phép thử: phân bố α từng ô, run có I_plat lệch (|z| > 3 theo MAD
toàn lưới), độ nhạy T1 khi bỏ hai run quanh lần sụt I_plat 13:37–13:40.
Không đổi kết cục đăng ký trước (`P2/numbers_e1b.json`).

Chạy: python code/e1b/posthoc_describe.py --runs P2/e1b/grid/runs.csv --out P2/e1b/posthoc_e1b.json
"""
import argparse
import json

import numpy as np
import pandas as pd

T1_NUM, T1_DEN = "b_main_x2.000_D25", "b_x2.000_D22_P4.5"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="P2/e1b/grid/runs.csv")
    ap.add_argument("--out", default="P2/e1b/posthoc_e1b.json")
    a = ap.parse_args()
    d = pd.read_csv(a.runs)
    d = d[d.kind == "main"].copy()
    med = d.I_plat_A.median()
    rsd = 1.4826 * np.median(np.abs(d.I_plat_A - med))
    d["z_Iplat"] = (d.I_plat_A - med) / rsd
    out = {"label": "HẬU NGHIỆM — mô tả, không thay kết cục đăng ký trước",
           "I_plat_median_A": med, "I_plat_robust_sd_A": rsd, "cells": {}}
    for pid, x in d.groupby("point_id", sort=False):
        al = x.alpha_I_m3.to_numpy()
        m = np.median(al)
        out["cells"][pid] = {
            "started": x.started.iloc[0], "mean": al.mean(), "sd": al.std(ddof=1),
            "median": m, "sd_mad": 1.4826 * np.median(np.abs(al - m)),
            "Tr_us_min": x.Tr_us.min(), "Tr_us_max": x.Tr_us.max()}
    out["I_plat_outliers_z3"] = d.loc[d.z_Iplat.abs() > 3, ["point_id", "run", "started", "I_plat_A", "z_Iplat", "alpha_I_m3"]].to_dict("records")
    num = d[d.point_id == T1_NUM].alpha_I_m3.std(ddof=1)
    den = d[(d.point_id == T1_DEN) & (~d.run.isin([4, 5]))].alpha_I_m3
    out["T1_sensitivity_drop_den_r4_r5"] = {"sd_den": den.std(ddof=1), "n_den": int(den.size),
                                             "R": num / den.std(ddof=1)}
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    print(json.dumps(out["T1_sensitivity_drop_den_r4_r5"]))


if __name__ == "__main__":
    main()
