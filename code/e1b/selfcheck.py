# -*- coding: utf-8 -*-
"""selfcheck.py — tự kiểm bắt buộc trước khi băm PREREG mini-E1b (PROMPT P2D Việc 1; CP2c2 nguyên tắc (i)).
 C1  a → 0 trùng Model 2 chữ nhật của oracle P1/s3b_check/common.py (Fourier: RV_n_fourier; miền thời gian: S_cum
     của oracle trên cùng lưới θ), sai tương đối ≤ 1e-9;
 C2  mô phỏng miền thời gian trực tiếp (rời rạc dt = 5 µs, ≥ 1e5 pha × 3 seed) trùng công thức (Fourier dạng xung)
     ≤ 1 % trên cả 8 ô. Thước đo: |SD_sim − SD_công thức| ≤ 1 % × SD_pred của ô (SD_pred gồm nhiễu và u_norm; ô
     P = 4,5T_r có SD_M2,h ≈ 0 nên tỉ lệ tương đối trên chính SD_M2,h không xác định). Báo cả sai tương đối thô;
 C3  tái lập SD_pred của 4 ô x = 2 trong P2/E1B_GRID_DRAFT.csv ≤ 2 %.
Ghi P2/e1b/selfcheck.json. Lệch ⇒ mã thoát 1 (DỪNG). Usage: python code/e1b/selfcheck.py --seed 23"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "P1" / "s3b_check"))
import common as O  # noqa: E402  (oracle, không sửa)
import model_shape as M  # noqa: E402
import mini_grid as G  # noqa: E402

A, TAU, UN = 0.08, 4500.0, 0.00084


def oracle_theta_var(c, Tr, n_theta):
    Tc = Tr / 2
    th = (np.arange(n_theta) + 0.5) / n_theta * Tr
    O_ = np.zeros(n_theta)
    for j in range(c["n"]):
        a0 = j * c["P_us"]
        O_ += O.S_cum(a0 + c["w_us"] - th, Tc, Tr) - O.S_cum(a0 - th, Tc, Tr)
    return float(np.var((Tr / Tc) * O_ / (c["n"] * c["w_us"]) - 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=23)
    ap.add_argument("--n-phase", type=int, default=100000)
    a = ap.parse_args()
    Tr = G.TR0
    Tc = Tr / 2
    cells, _ = G.geometry(Tr)
    out = dict(seed=a.seed, Tr_us=Tr, params=dict(a=A, tau_us=TAU, u_norm=UN), C1=[], C2=[], C3=[])
    ok = True
    for c in cells:
        P, w, n = c["P_us"], c["w_us"], c["n"]
        vf0 = M.var_fourier(w, P, Tc, Tr, n, 0.0, 1.0)
        vo = O.RV_n_fourier(w, P, Tc, Tr, n)
        vf_eps = M.var_fourier(w, P, Tc, Tr, n, 1e-12, TAU)
        st = M.nominal_starts(P, w, n, Tr)
        vt0 = M.var_m2h(st - 0.0, 0.0, P, w, n, Tc, Tr, 0.0, 1.0, 2048)
        vto = oracle_theta_var(c, Tr, 2048)
        rel = lambda x, y: abs(x - y) / max(abs(y), 1e-300)
        # biến thiên rất nhỏ (ô zero): so tuyệt đối trên SD (1e-9 × 1)
        r1 = dict(cell=c["point_id"], var_fourier_a0=vf0, var_oracle_fourier=vo, rel_fourier=rel(vf0, vo),
                  var_fourier_a_1e12=vf_eps, rel_limit=rel(vf_eps, vo),
                  var_time_a0=vt0, var_oracle_time=vto, rel_time=rel(vt0, vto),
                  abs_sd_time=abs(math.sqrt(vt0) - math.sqrt(vto)))
        r1["pass"] = bool((r1["rel_fourier"] <= 1e-9 or abs(math.sqrt(vf0) - math.sqrt(vo)) <= 1e-9)
                          and (r1["rel_limit"] <= 1e-9 or abs(math.sqrt(vf_eps) - math.sqrt(vo)) <= 1e-9)
                          and (r1["rel_time"] <= 1e-9 or r1["abs_sd_time"] <= 1e-9))
        ok &= r1["pass"]
        out["C1"].append(r1)
        # C2
        sims = []
        for s in range(3):
            rng = np.random.default_rng(a.seed * 100 + s)
            sims.append(M.direct_sim(rng, P, w, n, Tc, Tr, A, TAU, a.n_phase))
        sims = np.concatenate(sims)
        sd_sim = float(np.std(sims))
        vfs = M.var_fourier(w, P, Tc, Tr, n, A, TAU)
        vts = M.var_m2h(st, 0.0, P, w, n, Tc, Tr, A, TAU, 2048)
        sdn = M.sd_noise(n, P, w, Tr)
        sd_pred = math.sqrt(vfs + sdn ** 2 + UN ** 2)
        r2 = dict(cell=c["point_id"], n_phase=int(sims.size), sd_sim=sd_sim, sd_fourier=math.sqrt(vfs), sd_time=math.sqrt(vts),
                  sd_pred=sd_pred, dev_over_sdpred=abs(sd_sim - math.sqrt(vfs)) / sd_pred,
                  rel_raw=abs(sd_sim - math.sqrt(vfs)) / math.sqrt(vfs) if vfs > 0 else None,
                  time_vs_fourier_over_sdpred=abs(math.sqrt(vts) - math.sqrt(vfs)) / sd_pred,
                  mean_sim=float(np.mean(sims)))
        r2["pass"] = bool(r2["dev_over_sdpred"] <= 0.01 and r2["time_vs_fourier_over_sdpred"] <= 0.01)
        ok &= r2["pass"]
        out["C2"].append(r2)
        print("%-28s C1 %s rel_f=%.1e rel_t=%.1e | C2 sd_sim=%.6f sd_f=%.6f sd_t=%.6f dev/sdpred=%.4f %s" % (
            c["point_id"], r1["pass"], r1["rel_fourier"], r1["rel_time"], sd_sim, math.sqrt(vfs), math.sqrt(vts), r2["dev_over_sdpred"], r2["pass"]), flush=True)
    g = {r["point_id"]: r for r in csv.DictReader(open(ROOT / "P2/E1B_GRID_DRAFT.csv", encoding="utf-8"))}
    for c in cells:
        if abs(c["w_us"] / Tc - 2.0) > 1e-3:
            continue
        st = M.nominal_starts(c["P_us"], c["w_us"], c["n"], Tr)
        v = M.var_m2h(st, 0.0, c["P_us"], c["w_us"], c["n"], Tc, Tr, A, TAU, 2048)
        sdp = math.sqrt(v + M.sd_noise(c["n"], c["P_us"], c["w_us"], Tr) ** 2 + UN ** 2)
        ref = float(g[c["point_id"]]["sd_pred_E1b"])
        r3 = dict(cell=c["point_id"], sd_pred=sdp, sd_pred_draft=ref, rel=abs(sdp - ref) / ref)
        r3["pass"] = bool(r3["rel"] <= 0.02)
        ok &= r3["pass"]
        out["C3"].append(r3)
        print("C3 %-28s %.6f vs draft %.6f rel %.4f %s" % (c["point_id"], sdp, ref, r3["rel"], r3["pass"]))
    out["pass"] = bool(ok)
    (ROOT / "P2/e1b").mkdir(parents=True, exist_ok=True)
    (ROOT / "P2/e1b/selfcheck.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    print("SELFCHECK", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
