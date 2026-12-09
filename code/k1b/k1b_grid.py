#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""k1b_grid.py — lưới K1b (P3/k1b/K1B_GRID.csv) + công suất (P3/k1b/power_k1b.json). Chạy TRƯỚC khi băm.

SD α một run dùng cho công suất = max(1,5 × SD_pred Model 2 + nhiễu, 0,0009); 0,0009 ≈ SD lớn nhất đo được ở ba ô κ ≈ 1
của K1 (0,00045–0,00087). κ = 0,998713, T_r = 66 730,118 µs (K1, 0x387F).
Luật: công suất không đạt (P(ĐẠT|H1) < 0,85 hoặc P(ĐẠT|H0) > 0,05) ⇒ exit 3, sửa thiết kế trước khi băm."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "k1"))
import k1b_lib as L  # noqa: E402
import k1_lib as KL  # noqa: E402

KAPPA, TR = 0.998713349, 66730.117865735


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-grid", default=str(ROOT / "P3" / "k1b" / "K1B_GRID.csv"))
    ap.add_argument("--out-json", default=str(ROOT / "P3" / "k1b" / "power_k1b.json"))
    ap.add_argument("--n-sim", type=int, default=4000)
    a = ap.parse_args()
    rows = L.grid_rows(TR)
    for r in rows:
        w, P, n = r["w_ms"] * 1e3, r["P_us"], r["n_pulses"]
        v = KL.var_ideal(TR, KAPPA, P, w, n, n_th=256)
        sn = KL.sd_noise(n, P, w, TR, KAPPA, KL.SIGMA_UV["0x387F"])
        r["sd_pred"] = round(math.sqrt(v + sn ** 2), 7)
        r["sd_power"] = round(max(1.5 * r["sd_pred"], 0.0009), 7)
        r["alpha_H1"] = round(0.565 / r["w_ms"], 6)
    Path(a.out_grid).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out_grid, "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        wr.writerows(rows)
    wc = [r for r in rows if r["role"] == "width"]
    pw = L.power([r["sd_power"] for r in wc], [r["w_ms"] for r in wc], n_sim=a.n_sim)
    ok = pw["H1"]["PASS"] >= 0.85 and pw["H0"]["PASS"] <= 0.05 and pw["H0w"]["PASS"] <= 0.05
    out = dict(kappa=KAPPA, Tr_us=TR, reps=L.REPS, n_sim=a.n_sim, seed=L.SEED, criteria=dict(dBIC_min=L.DBIC_MIN, R2_min=L.R2_MIN,
               q0_band_ms=L.Q0_BAND, c_max=L.C_MAX), sd_power={r["point_id"]: r["sd_power"] for r in wc}, power=pw, power_ok=ok)
    Path(a.out_json).write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    for r in rows:
        print("%-11s %-9s w %6.3f gap %7d n %5d D %6.2f%% gap/τ %6.1f train %5.1f s sd_pred %.5f" % (
            r["point_id"], r["role"], r["w_ms"], r["gap_us"], r["n_pulses"], r["D_actual_pct"], r["gap_over_tau"], r["train_s"], r["sd_pred"]))
    for k, v in pw.items():
        print(k, v)
    print("POWER", "OK" if ok else "KHÔNG ĐẠT")
    return 0 if ok else 3


if __name__ == "__main__":
    sys.exit(main())
