# -*- coding: utf-8 -*-
"""K0 tự kiểm (trước khi băm). Không đọc α của run nào; chỉ hình học (nhãn CNVR) của vài run E1.
  C1: T_poll = T_r  ⇒ Var trùng Model 2 hiện có (e1_host.predicted_var_m2_from_starts), tương đối ≤ 1e-6.
  C2: mô phỏng miền thời gian trực tiếp (k0_lib.direct_sim) so với công thức lưới, |ΔSD|/SD ≤ 1 % (9 trường hợp).
  C3: T_poll = m·T_r ⇒ dạng Fourier Model 2 với T_r → T_poll (oracle S3b common.RV_n_fourier), |ΔSD|/SD ≤ 1 %.
  C4: độ phân giải lưới 256×512 (θ×ψ) so với 512×1024 trên run thật, |ΔSD|/SD ≤ 0,5 %.
Ghi P2/k0/selfcheck.json. Usage: python code/k0/k0_selfcheck.py"""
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
sys.path.insert(0, str(HERE.parent / "p2c"))
sys.path.insert(0, str(ROOT / "P1" / "s3b_check"))
import common as S3B  # noqa: E402
import e1_host  # noqa: E402
import k0_lib as K  # noqa: E402
import p2c_lib as PL  # noqa: E402

TR = 133277.98


def load_run(pid, run):
    rows = list(csv.DictReader(open(ROOT / "P2/e1/runs.csv", encoding="utf-8")))
    r = [x for x in rows if x["point_id"] == pid and int(x["run"]) == run][0]
    return PL.Run(r, np.load(ROOT / "P2/e1/raw" / ("%s_r%02d.npz" % (pid, run))))


def main():
    out = {}
    # C1
    c1 = []
    for pid in ("main_x2.000_D25", "kband_x0.50_D25_K0.25", "null_x0.70_D10_pair_n127"):
        R = load_run(pid, 1)
        k = np.arange(int(R.k[-1]) + 1)
        tf = R.icpt + R.slope * k                       # đủ chỉ số (lấp chuyển đổi thiếu)
        starts, ready = tf - R.Tr, tf.copy()
        v_k0 = K.var_poll(starts, ready, 0.5 * R.Tr, R.Tr, R.slope, R.t0, R.P, R.w, R.n, 256, 8)
        v_m2 = e1_host.predicted_var_m2_from_starts(starts / 1e3, R.t0 / 1e3, R.P / 1e3, R.w / 1e3, R.n,
                                                      0.5 * R.Tr / 1e3, R.Tr / 1e3, n_theta=256)
        c1.append(dict(point_id=pid, var_k0=v_k0, var_m2=v_m2, rel=abs(v_k0 - v_m2) / v_m2))
    out["C1"] = dict(cases=c1, max_rel=max(c["rel"] for c in c1), pass_=max(c["rel"] for c in c1) <= 1e-6)
    # C2
    rng = np.random.default_rng(2401)
    c2 = []
    for (P, w, n) in ((533000.0, 133280.0, 20), (466480.0, 46650.0, 25), (262580.0, 13330.0, 40)):
        for Tp in K.TPOLLS_US:
            st, rd = K.ideal_geometry(TR, Tp, P, w, n)
            sd_f = math.sqrt(K.var_poll(st, rd, TR / 2, TR, Tp, 0.0, P, w, n, 512, 512))
            a = K.direct_sim(rng, TR, TR / 2, Tp, P, w, n, 60000)
            sd_d = float(np.std(a))
            c2.append(dict(P=P, w=w, n=n, Tpoll=Tp, sd_formula=sd_f, sd_direct=sd_d, mean_direct=float(np.mean(a)),
                           rel=abs(sd_d - sd_f) / sd_f))
            print("C2", P, w, n, Tp, sd_f, sd_d, c2[-1]["rel"], flush=True)
    out["C2"] = dict(cases=c2, max_rel=max(c["rel"] for c in c2), pass_=max(c["rel"] for c in c2) <= 0.01)
    # C3
    c3 = []
    for m in (3, 7):
        for (P, w, n) in ((533000.0, 133280.0, 60), (466480.0, 46650.0, 120)):
            Tp = m * TR
            st, rd = K.ideal_geometry(TR, Tp, P, w, n)
            sd_f = math.sqrt(K.var_poll(st, rd, TR / 2, TR, Tp, 0.0, P, w, n, 512, 64 * m))   # ψ chia hết cho m: các lớp dư cùng trọng số
            sd_o = math.sqrt(S3B.RV_n_fourier(w, P, TR / 2, Tp, n))
            c3.append(dict(m=m, P=P, w=w, n=n, sd_grid=sd_f, sd_fourier=sd_o, rel=abs(sd_f - sd_o) / sd_o))
            print("C3", m, P, w, n, sd_f, sd_o, flush=True)
    out["C3"] = dict(cases=c3, max_rel=max(c["rel"] for c in c3), pass_=max(c["rel"] for c in c3) <= 0.01)
    # C4
    c4 = []
    for pid in ("main_x2.000_D25", "main_x0.200_D10", "kband_x1.00_D25_K0.25"):
        R = load_run(pid, 2)
        for Tp in K.TPOLLS_US:
            a = math.sqrt(K.var_poll_run(R, Tp, 256, 512))
            b = math.sqrt(K.var_poll_run(R, Tp, 512, 1024))
            c4.append(dict(point_id=pid, Tpoll=Tp, sd_256x512=a, sd_512x1024=b, rel=abs(a - b) / b))
    out["C4"] = dict(cases=c4, max_rel=max(c["rel"] for c in c4), pass_=max(c["rel"] for c in c4) <= 0.005)
    out["PASS"] = all(out[c]["pass_"] for c in ("C1", "C2", "C3", "C4"))
    (ROOT / "P2/k0").mkdir(parents=True, exist_ok=True)
    json.dump(out, open(ROOT / "P2/k0/selfcheck.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({c: out[c]["max_rel"] for c in ("C1", "C2", "C3", "C4")}), "PASS" if out["PASS"] else "FAIL")


if __name__ == "__main__":
    main()
