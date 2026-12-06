# -*- coding: utf-8 -*-
"""K0 thiết kế (TRƯỚC khi băm): dự đoán từng run, chọn ô, khoảng MC, công suất, pha logger ψ của từng run.
KHÔNG dùng dòng I của train và không dùng α của run nào (đối tượng Run có nạp nhưng không đọc): chỉ nhãn CNVR (hình học), t0/t1, n, P, D_meas.

  * Run: E1 (P2/e1/runs.csv) + mini-E1b (P2/e1b/grid/runs.csv), kind = main, luật loại §10 PREREG E1
    (e1_campaign.classify_cell), tối đa 30 run hợp lệ đầu tiên mỗi ô.
  * V_i(T_poll) = Var_{θ,ψ} α trên cửa sổ thật của run i (k0_lib.var_poll_run, lưới 256 × 512, κ = 0,5, T_r của run).
  * SD_pred(ô, T_poll)² = trung bình_i V_i + SD_noise,poll² (hình học danh định = trung vị của run).
  * Ô vào phép thử khi SD_pred ≥ 0,0025 (sàn hiệu lực, CP2d).
  * Khoảng MC: dùng đúng hình học của 30 run thật của ô (nhãn CNVR làm trơn, T_r của từng run đo từ chính run,
    sai số chuẩn ≈ 0,1 µs nên không thêm u(T_r)); κ dùng chung mỗi lượt (7 mức đều trên 0,5 ± 0,00075);
    mỗi run một (θ, ψ) đều trên bảng 128 × 256; nhiễu Gauss SD_noise,poll; tỉ số SD_sim / SD_pred,sim
    (SD_pred,sim² = trung bình_i Var bảng_i(κ = 0,5) + SD_noise²); khoảng = phân vị 2,5 / 97,5 % của 2000 lượt.
  * Công suất (2000 lượt độc lập): P(ĐẠT | mô hình); P(ĐẠT | H_full: thưa hoá không đổi SD, SD = Model 2 đủ nhịp).
  * ψ của từng run (luật ghi trước): rng = default_rng(25); thứ tự (dataset, point_id, run, T_poll) tăng dần;
    ψ = rng.uniform(0, T_poll).
Ghi P2/k0/pred_runs.csv, P2/K0_CELLS.csv, P2/k0/k0_design.json.
Usage: python code/k0/k0_design.py [--procs 4]"""
import argparse
import csv
import json
import math
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "p2c"))
sys.path.insert(0, str(HERE.parent / "e1b"))
import e1_campaign as EC  # noqa: E402
import e1_host  # noqa: E402
import k0_lib as K  # noqa: E402
import model_shape as MS  # noqa: E402  (chỉ sd_noise đủ nhịp của E1)
import p2c_lib as PL  # noqa: E402

REPS = 30
FLOOR = 0.0025
KAPPAS = 0.5 + np.linspace(-0.00075, 0.00075, 7)
SEED_PSI = 25
SEED_MC = 2501
SEED_POW = 2502
N_BAND = 2000
N_POW = 2000
DATASETS = {"e1": ("P2/e1/runs.csv", "P2/e1/raw"), "e1b": ("P2/e1b/grid/runs.csv", "P2/e1b/grid/raw")}


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def select_runs():
    """-> list of (dataset, point_id, run, row) đã qua luật loại, tối đa 30 / ô, theo thứ tự run."""
    out, excluded = [], []
    for ds, (rc, _) in DATASETS.items():
        rows = [r for r in csv.DictReader(open(ROOT / rc, encoding="utf-8")) if r.get("kind", "main") == "main"]
        pids = []
        for r in rows:
            if r["point_id"] not in pids:
                pids.append(r["point_id"])
        for pid in pids:
            rr = sorted([r for r in rows if r["point_id"] == pid], key=lambda r: int(r["run"]))
            valid, exc = EC.classify_cell(rr)
            excluded += [dict(dataset=ds, point_id=pid, run=int(r["run"]), reasons=rs) for r, rs in exc]
            for r in valid[:REPS]:
                out.append((ds, pid, int(r["run"]), r))
    return out, excluded


def load(ds, pid, run, row):
    z = np.load(ROOT / DATASETS[ds][1] / ("%s_r%02d.npz" % (pid, run)))
    return PL.Run(row, z)


def per_run(args):
    ds, pid, run, row = args
    R = load(ds, pid, run, row)
    res = dict(dataset=ds, point_id=pid, run=run, Tr=R.Tr, P=R.P, w=R.w, n=R.n)
    for Tp in K.TPOLLS_US:
        res["V_%d" % int(Tp / 1000)] = K.var_poll_run(R, Tp)
    st = R.t_fit[R.sel] - R.Tr
    res["V_full"] = e1_host.predicted_var_m2_from_starts(st / 1e3, R.t0 / 1e3, R.P / 1e3, R.w / 1e3, R.n,
                                                          0.5 * R.Tr / 1e3, R.Tr / 1e3, n_theta=1024)
    return res


def combo_mc(args):
    """Một tổ hợp (ô, T_poll): bảng α(θ, ψ; κ) cho từng run thật, MC khoảng (kb) và MC công suất (kp)."""
    key, runs, Tp, sdn, kb, kp, seed = args
    nth, nps = 128, 256
    tabs = []
    Vn = []
    for (ds, pid, run, row) in runs:
        R = load(ds, pid, run, row)
        starts, ready = K.run_geometry(R)
        ps = (np.arange(nps) + 0.5) / nps * Tp
        M = K.multiplicity(ready, Tp, ps)
        th = (np.arange(nth) + 0.5) / nth * R.Tr
        t = np.empty((len(KAPPAS), nth, nps), dtype=np.float32)
        for i, kap in enumerate(KAPPAS):
            Tc = kap * R.Tr
            A = K.overlap_table(starts, Tc, R.t0, R.P, R.w, R.n, th)
            t[i] = (Tp / Tc) * (A @ M.T) / (R.n * R.w) - 1.0
        tabs.append(t)
        Vn.append(float(np.var(t[len(KAPPAS) // 2].astype(float))))
    tabs = np.stack(tabs)                                   # (30, 7, nth, nps)
    pred = math.sqrt(float(np.mean(Vn)) + sdn ** 2)
    rng = np.random.default_rng(seed)

    def mc(kidx):
        Rn = kidx.size
        ri = np.broadcast_to(np.arange(tabs.shape[0])[None, :], (Rn, tabs.shape[0]))
        ti = rng.integers(0, nth, ri.shape)
        pi = rng.integers(0, nps, ri.shape)
        a = tabs[ri, kidx[:, None], ti, pi].astype(float) + rng.normal(0.0, sdn, ri.shape)
        return a.std(axis=1, ddof=1)

    sdb = mc(kb)
    sdp = mc(kp)
    q = sdb / pred
    return key, float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5)), pred, sdp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    runs, excluded = select_runs()
    print("runs", len(runs), "excluded", len(excluded), flush=True)
    with Pool(a.procs) as pool:
        pr = pool.map(per_run, runs, chunksize=8)
    # ψ theo luật ghi trước
    rng_psi = np.random.default_rng(SEED_PSI)
    order = sorted(range(len(pr)), key=lambda i: (pr[i]["dataset"], pr[i]["point_id"], pr[i]["run"]))
    for i in order:
        for Tp in K.TPOLLS_US:
            pr[i]["psi_%d" % int(Tp / 1000)] = float(rng_psi.uniform(0.0, Tp))
    keys = ["dataset", "point_id", "run", "Tr", "P", "w", "n", "V_full"] + ["V_%d" % int(t / 1000) for t in K.TPOLLS_US] + \
           ["psi_%d" % int(t / 1000) for t in K.TPOLLS_US]
    (ROOT / "P2/k0").mkdir(parents=True, exist_ok=True)
    with open(ROOT / "P2/k0/pred_runs.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        for i in order:
            wr.writerow({k: pr[i][k] for k in keys})
    # ô
    cells = {}
    for p in pr:
        cells.setdefault((p["dataset"], p["point_id"]), []).append(p)
    combos, rows = [], []
    for (ds, pid), ps in cells.items():
        Tr = float(np.median([p["Tr"] for p in ps]))
        P = float(np.median([p["P"] for p in ps]))
        w = float(np.median([p["w"] for p in ps]))
        n = int(np.median([p["n"] for p in ps]))
        sdn_full = MS.sd_noise(n, P, w, Tr)
        sd_full = math.sqrt(float(np.mean([p["V_full"] for p in ps])) + sdn_full ** 2)
        for Tp in K.TPOLLS_US:
            sdn = K.sd_noise_poll(n, P, w, Tr, Tp)
            V = [p["V_%d" % int(Tp / 1000)] for p in ps]
            sdp = math.sqrt(float(np.mean(V)) + sdn ** 2)
            row = dict(dataset=ds, point_id=pid, Tpoll_ms=int(Tp / 1000), n_runs=len(ps), Tr_us=Tr, P_us=P, w_us=w, n=n,
                       kappa_eff=0.5 * Tr / Tp, sd_pred=sdp, sd_noise=sdn, sd_full=sd_full, included=bool(sdp >= FLOOR and len(ps) >= REPS))
            rows.append(row)
            if row["included"]:
                combos.append(("%s|%s|%d" % (ds, pid, int(Tp / 1000)), Tr, Tp, P, w, n))
    print("combos included", len(combos), "of", len(rows), flush=True)
    rk = np.random.default_rng(SEED_MC)
    kb = rk.integers(0, len(KAPPAS), N_BAND)
    kp = np.random.default_rng(SEED_POW).integers(0, len(KAPPAS), N_POW)
    rowmap = {"%s|%s|%d" % (r["dataset"], r["point_id"], r["Tpoll_ms"]): r for r in rows}
    byc = {}
    for t in runs:
        byc.setdefault((t[0], t[1]), []).append(t)
    jobs = [(key, byc[(rowmap[key]["dataset"], rowmap[key]["point_id"])], Tp, rowmap[key]["sd_noise"], kb, kp, SEED_MC + 10 + ci)
            for ci, (key, Tr, Tp, P, w, n) in enumerate(combos)]
    with Pool(a.procs) as pool:
        res = pool.map(combo_mc, jobs, chunksize=1)
    sim_pow, pred_pow, lo_, hi_, keys_ = [], [], [], [], []
    for key, lo, hi, pred, sdp in res:
        r = rowmap[key]
        r["lo"], r["hi"], r["sd_pred_mc"] = lo, hi, pred
        sim_pow.append(sdp)
        pred_pow.append(np.full(sdp.shape, pred))
        lo_.append(lo)
        hi_.append(hi)
        keys_.append(key)
    sim_pow, pred_pow = np.array(sim_pow), np.array(pred_pow)        # (C, N_POW)
    lo_, hi_ = np.array(lo_)[:, None], np.array(hi_)[:, None]
    q = sim_pow / pred_pow
    frac = ((q >= lo_) & (q <= hi_)).mean(axis=0)
    x = np.log(pred_pow)
    y = np.log(sim_pow)
    xm, ym = x.mean(axis=0), y.mean(axis=0)
    slope = ((x - xm) * (y - ym)).sum(axis=0) / ((x - xm) ** 2).sum(axis=0)
    pass_model = (frac >= 0.90) & (slope >= 0.9) & (slope <= 1.1)
    # H_full: SD thật = SD Model 2 đủ nhịp (thưa hoá không đổi gì), giữ biến thiên lấy mẫu của mô hình
    full = np.array([rowmap[k]["sd_full"] for k in keys_])[:, None]
    predc = np.array([rowmap[k]["sd_pred"] for k in keys_])[:, None]
    q_alt = (full / predc) * (sim_pow / pred_pow)
    frac_alt = ((q_alt >= lo_) & (q_alt <= hi_)).mean(axis=0)
    y_alt = np.log(full * sim_pow / pred_pow)
    x_alt = np.log(np.broadcast_to(predc, y_alt.shape))
    xa, ya = x_alt.mean(axis=0), y_alt.mean(axis=0)
    slope_alt = ((x_alt - xa) * (y_alt - ya)).sum(axis=0) / ((x_alt - xa) ** 2).sum(axis=0)
    pass_alt = (frac_alt >= 0.90) & (slope_alt >= 0.9) & (slope_alt <= 1.1)
    with open(ROOT / "P2/K0_CELLS.csv", "w", newline="", encoding="utf-8") as fh:
        ks = ["dataset", "point_id", "Tpoll_ms", "n_runs", "Tr_us", "P_us", "w_us", "n", "kappa_eff", "sd_pred", "sd_pred_mc",
              "sd_noise", "sd_full", "included", "lo", "hi"]
        wr = csv.DictWriter(fh, fieldnames=ks)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: r.get(k, "") for k in ks})
    des = dict(label="K0 thiết kế — trước khi băm prereg-k0-v1; không đọc α",
               n_runs=len(pr), excluded=excluded, n_combos=len(rows), n_included=len(combos),
               included_by_Tpoll={str(int(t / 1000)): sum(1 for r in rows if r["included"] and r["Tpoll_ms"] == int(t / 1000)) for t in K.TPOLLS_US},
               floor=FLOOR, seeds=dict(psi=SEED_PSI, mc=SEED_MC, pow=SEED_POW), n_band=N_BAND, n_pow=N_POW,
               kappas=KAPPAS.tolist(),
               power=dict(model=dict(p_pass=float(pass_model.mean()), frac_mean=float(frac.mean()), frac_p05=float(np.percentile(frac, 5)),
                                     slope_mean=float(slope.mean()), slope_p025=float(np.percentile(slope, 2.5)), slope_p975=float(np.percentile(slope, 97.5)),
                                     p_frac=float((frac >= 0.9).mean()), p_slope=float(((slope >= 0.9) & (slope <= 1.1)).mean())),
                          H_full=dict(p_pass=float(pass_alt.mean()), frac_mean=float(frac_alt.mean()), slope_mean=float(slope_alt.mean()))),
               median_ratio_full_over_poll=float(np.median(full / predc)))
    json.dump(des, open(ROOT / "P2/k0/k0_design.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(json.dumps({k: des[k] for k in ("n_runs", "n_combos", "n_included", "included_by_Tpoll", "power", "median_ratio_full_over_poll")},
                     ensure_ascii=False))


if __name__ == "__main__":
    main()
