# -*- coding: utf-8 -*-
"""mini_grid.py — Đề tài 22, mini-E1b (CP2c2 QĐ 1–3). Hình học 8 ô + 2 ô CHAR, chốt hình học theo T_r đo đầu phiên,
khoảng chấp nhận MC từng ô, k toàn lưới, khoảng T1 và công suất (dạng xung / nền hằng số / xung chữ nhật).

Mọi dự đoán là HÀM của floor_params.json (đo ở CHAR) + T_r phiên; không dùng dữ liệu ô kiểm.

  python code/e1b/mini_grid.py --design                 # ghi P2/E1B_MINI_GRID_DESIGN.csv + P2/E1B_CHAR_GRID_DESIGN.csv
  python code/e1b/mini_grid.py --finalize --tr-json X --params P2/e1b/floor_params.json --out-grid P2/E1B_MINI_GRID.csv
         --out-char P2/e1b/E1B_CHAR_GRID.csv --out-json P2/e1b/mini_bands.json [--seed 23]
  python code/e1b/mini_grid.py --power-draft            # công suất với tham số NHÁP P2C (trước CHAR; PREREG v1)
"""
import argparse
import csv
import json
import math
import multiprocessing as mp
import random
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import model_shape as M  # noqa: E402

TR0 = 133287.33                 # µs, T_r mà nháp E1B_GRID_DRAFT dùng (rig_char_22)
U_TR_US = 10.94                 # µs: SD của T_r từng run trong E1 (1170 run, trôi trong phiên) — Type A từ E1
KAPPA0, KAPPA_HALF = 0.5, 0.00075
RUNS = 30
C_CONST = None                  # nền hằng số: đọc từ numbers_p2c.json (trung bình c_bench hai nửa)
P_FALSE_TARGET = 0.05
N_THETA = 1024

# 8 ô mini-E1b (CP2c2 QĐ 1), lấy từ P2/E1B_GRID_DRAFT.csv (w, gap, n tại T_r = TR0)
CELLS = ["b_main_x2.000_D25", "b_x2.000_D22_P4.5", "b_x2.000_D19_P5.25", "b_main_x2.000_D10",
         "b_main_x1.000_D10", "b_kband_x1.00_D25_K0.50", "b_null_x0.35_D05", "b_null_x0.70_D10_pair_n127"]
T1_NUM, T1_DEN = "b_main_x2.000_D25", "b_x2.000_D22_P4.5"
# CHAR (FLOOR_TERM §3, sửa: w ≤ 300 ms là chốt firmware ⇒ char_x6 (w = 3T_r) đổi thành char_x4.4 (w = 2,2T_r))
CHAR = [dict(point_id="char_x4.4_inc", role="char_main", w_over_Tr=2.2, P_over_Tr=9.13, runs=20),
        dict(point_id="char_x1.3_inc", role="char_cross", w_over_Tr=0.65, P_over_Tr=2.613, runs=10)]


def draft_rows():
    g = {r["point_id"]: r for r in csv.DictReader(open(ROOT / "P2/E1B_GRID_DRAFT.csv", encoding="utf-8"))}
    out = []
    for pid in CELLS:
        r = g[pid]
        out.append(dict(point_id=pid, role=r["role"].split(":")[0], src=r["src"], w_us=float(r["w_us"]),
                        P_us=float(r["P_us"]), n=int(r["n"])))
    return out


def geometry(Tr):
    """Hình học chốt theo T_r: giữ w/T_r, P/T_r và n của nháp; µs nguyên như firmware."""
    s = Tr / TR0
    cells = []
    for c in draft_rows():
        w = int(round(c["w_us"] * s)); P = c["P_us"] * s; gap = int(round(P - w))
        cells.append(dict(c, w_us=w, gap_us=gap, P_us=w + gap, runs=RUNS))
    chars = []
    for c in CHAR:
        w = int(round(c["w_over_Tr"] * Tr)); gap = int(round(c["P_over_Tr"] * Tr)) - w
        n = int(round(60e6 / (w + gap)))
        chars.append(dict(point_id=c["point_id"], role=c["role"], src="CHAR", w_us=w, gap_us=gap, P_us=w + gap, n=n, runs=c["runs"]))
    return cells, chars


def write_grid(path, cells, Tr, extra=None):
    keys = ["point_id", "role", "src", "w_ms", "D_actual_pct", "gap_us", "P_ms", "n_pulses", "runs", "x", "P_over_Tr", "Tr_us"]
    ex = sorted({k for c in cells for k in (extra or {}).get(c["point_id"], {})})
    with open(path, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys + ex)
        wr.writeheader()
        for c in cells:
            row = dict(point_id=c["point_id"], role=c["role"], src=c["src"], w_ms="%.3f" % (c["w_us"] / 1e3),
                       D_actual_pct="%.4f" % (100 * c["w_us"] / c["P_us"]), gap_us=c["gap_us"], P_ms="%.3f" % (c["P_us"] / 1e3),
                       n_pulses=c["n"], runs=c["runs"], x="%.5f" % (c["w_us"] / (Tr / 2)), P_over_Tr="%.5f" % (c["P_us"] / Tr),
                       Tr_us="%.3f" % Tr)
            row.update((extra or {}).get(c["point_id"], {}))
            wr.writerow(row)


# ───────────────────────── MC ─────────────────────────
DELTA_Z = np.array([-1.5, -0.75, 0.0, 0.75, 1.5])          # lượng tử hoá N(0,1) thành 5 mức (xác suất bên dưới)
DELTA_P = np.diff(stats.norm.cdf(np.concatenate([[-np.inf], (DELTA_Z[1:] + DELTA_Z[:-1]) / 2, [np.inf]])))
KAPPAS = KAPPA0 + np.linspace(-KAPPA_HALF, KAPPA_HALF, 7)


def _tables(args):
    c, Tr, kap, dz, taus = args
    Tri = Tr + dz * U_TR_US
    st = M.nominal_starts(c["P_us"], c["w_us"], c["n"], Tri)
    r0 = M.alpha_theta(st, 0.0, c["P_us"], c["w_us"], c["n"], kap * Tri, Tri, 0.0, 1.0, N_THETA)
    ex = {t: M.alpha_theta(st, 0.0, c["P_us"], c["w_us"], c["n"], kap * Tri, Tri, 1.0, t, N_THETA) - r0 for t in taus}
    return (c["point_id"], round(kap, 6), float(dz)), (r0, ex)


def build_tables(cells, Tr, taus, procs=4):
    jobs = [(c, Tr, k, dz, taus) for c in cells for k in KAPPAS for dz in DELTA_Z]
    with mp.Pool(procs) as pool:
        res = pool.map(_tables, jobs, chunksize=4)
    return dict(res)


def boot_ci_ratio(x, y, rng, B):
    i = rng.integers(0, len(x), (B, len(x)))
    j = rng.integers(0, len(y), (B, len(y)))
    r = np.std(x[i], axis=1, ddof=1) / np.std(y[j], axis=1, ddof=1)
    return np.quantile(r, [0.025, 0.975])


def mc(cells, Tr, params, seed, n_band=2000, n_pow=2000, procs=4, c_const=None, boot_B=999):
    """params: a, tau_us, u_norm, u_norm_df, boot (list [a, tau]), a_step, tau_step."""
    rng = np.random.default_rng(seed)
    a0, t0, un0 = params["a"], params["tau_us"], params["u_norm"]
    boot = np.array(params.get("boot") or [[a0, t0]], float)
    tstep = params["tau_step"]
    taus = sorted({round(t + d, 3) for t in set(boot[:, 1].tolist()) | {t0} for d in (-tstep / 2, 0.0, tstep / 2) if t + d > 0})
    T = build_tables(cells, Tr, taus, procs)
    pids = [c["point_id"] for c in cells]
    noise = {c["point_id"]: M.sd_noise(c["n"], c["P_us"], c["w_us"], Tr) for c in cells}

    def central_var(pid, dz):
        r0, ex = T[(pid, KAPPA0, float(dz))]
        return float(np.var(r0 + a0 * ex[t0]))

    vc = {p: np.array([central_var(p, dz) for dz in DELTA_Z]) for p in pids}
    vrect = {p: float(np.var(T[(p, KAPPA0, 0.0)][0])) for p in pids}

    def draw_params():
        b = boot[rng.integers(len(boot))]
        a = b[0] + rng.uniform(-params["a_step"] / 2, params["a_step"] / 2)
        t = round(b[1] + rng.choice([-tstep / 2, 0.0, tstep / 2]), 3)
        if t not in taus:
            t = round(b[1], 3)
        k = round(float(rng.choice(KAPPAS)), 6)
        un = un0 * math.sqrt(rng.chisquare(params["u_norm_df"]) / params["u_norm_df"])
        return max(a, 0.0), t, k, un

    def sim(model):
        """Một bản sao lưới: SD_obs, SD_pred (như phân tích: tham số trung tâm, T_r từng run) và α của từng ô."""
        a, t, k, un = draw_params()
        out = {}
        for p in pids:
            di = rng.choice(len(DELTA_Z), RUNS, p=DELTA_P)
            th = rng.integers(0, N_THETA, RUNS)
            al = np.empty(RUNS)
            for i in range(RUNS):
                r0, ex = T[(p, k, float(DELTA_Z[di[i]]))]
                al[i] = r0[th[i]] + (a * ex[t][th[i]] if model == "shape" else 0.0)
            sdn = {"shape": math.hypot(noise[p], un), "const": math.hypot(noise[p], c_const), "rect": noise[p]}[model]
            al += rng.normal(0.0, sdn, RUNS)
            sp = math.sqrt(float(np.mean(vc[p][di])) + noise[p] ** 2 + un0 ** 2)
            out[p] = (float(np.std(al, ddof=1)), sp, al)
        return out

    band_ratio = {p: [] for p in pids}
    t1r = []
    for _ in range(n_band):
        s = sim("shape")
        for p in pids:
            band_ratio[p].append(s[p][0] / s[p][1])
        t1r.append(s[T1_NUM][0] / s[T1_DEN][0])
    bands = {p: [float(np.quantile(band_ratio[p], 0.025)), float(np.quantile(band_ratio[p], 0.975))] for p in pids}
    t1_band = [float(np.quantile(t1r, 0.025)), float(np.quantile(t1r, 0.975))]

    def evaluate(s):
        fails = [p for p in pids if not (bands[p][0] <= s[p][0] / s[p][1] <= bands[p][1])]
        ratio = s[T1_NUM][0] / s[T1_DEN][0]
        ci = boot_ci_ratio(s[T1_NUM][2], s[T1_DEN][2], rng, boot_B)
        t1 = bool(t1_band[0] <= ratio <= t1_band[1] and ci[0] > 1.0)
        return fails, t1

    powr = {}
    nf_shape = None
    for model in ("shape", "const", "rect"):
        ev = [evaluate(sim(model)) for _ in range(n_pow)]
        nf = np.array([len(f) for f, _ in ev])
        t1 = np.array([t for _, t in ev])
        if model == "shape":
            nf_shape = nf
            k = next(kk for kk in range(len(pids) + 1) if np.mean(nf > kk) <= P_FALSE_TARGET)
            p_cell = {p: float(np.mean([p in f for f, _ in ev])) for p in pids}
        powr[model] = dict(p_T1=float(t1.mean()), p_T2=None, p_pass=None, nf=nf, t1=t1)
    for model in powr:
        nf, t1 = powr[model].pop("nf"), powr[model].pop("t1")
        powr[model]["p_T2"] = float(np.mean(nf <= k))
        powr[model]["p_pass"] = float(np.mean((nf <= k) & t1))
        powr[model]["mean_fails"] = float(nf.mean())
    pred = {}
    for c in cells:
        p = c["point_id"]
        pred[p] = dict(sd_M2_rect=math.sqrt(vrect[p]), sd_M2_shape=math.sqrt(float(np.dot(DELTA_P, vc[p]))), sd_noise=noise[p],
                       u_norm=un0, sd_pred=math.sqrt(float(np.dot(DELTA_P, vc[p])) + noise[p] ** 2 + un0 ** 2),
                       sd_pred_const=math.sqrt(vrect[p] + noise[p] ** 2 + c_const ** 2), sd_pred_rect=math.hypot(math.sqrt(vrect[p]), noise[p]),
                       lo=bands[p][0], hi=bands[p][1], p_false_fail_cell=p_cell[p])
    t1_pred = dict(shape=pred[T1_NUM]["sd_pred"] / pred[T1_DEN]["sd_pred"],
                   const=pred[T1_NUM]["sd_pred_const"] / pred[T1_DEN]["sd_pred_const"],
                   rect=pred[T1_NUM]["sd_pred_rect"] / pred[T1_DEN]["sd_pred_rect"])
    return dict(seed=seed, Tr_us=Tr, u_Tr_us=U_TR_US, kappa=[KAPPA0, KAPPA_HALF], params=dict(params, boot=None, n_boot=len(boot)),
                c_const=c_const, n_band=n_band, n_pow=n_pow, boot_B_mc=boot_B, cells=pred, k=int(k),
                p_false_fail_grid=float(np.mean(nf_shape > k)), T1=dict(num=T1_NUM, den=T1_DEN, band=t1_band, pred=t1_pred),
                power=powr, stop_const=bool(powr["const"]["p_pass"] > 0.10))


def c_const_p2c():
    n = json.load(open(ROOT / "P2/numbers_p2c.json", encoding="utf-8"))
    h = n["halves"]
    return float(np.mean([h[k]["c_bench"] for k in h if isinstance(h[k], dict) and "c_bench" in h[k]]))


DRAFT_PARAMS = dict(a=0.08, tau_us=4500.0, u_norm=0.00084, u_norm_df=29, boot=None, a_step=0.01, tau_step=1500.0,
                    note="NHÁP P2C E-b (a 0,08 [0,07; 0,08]; τ 4,5 ms trên lưới 2/3/4,5/6 ms) — chỉ để tính công suất trước CHAR")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", action="store_true")
    ap.add_argument("--finalize", action="store_true")
    ap.add_argument("--power-draft", action="store_true")
    ap.add_argument("--tr-json")
    ap.add_argument("--params")
    ap.add_argument("--out-grid")
    ap.add_argument("--out-char")
    ap.add_argument("--out-json")
    ap.add_argument("--seed", type=int, default=23)
    ap.add_argument("--n-band", type=int, default=2000)
    ap.add_argument("--n-pow", type=int, default=2000)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--char-only", action="store_true", help="chỉ ghi lưới CHAR theo T_r (trước CHAR)")
    a = ap.parse_args()
    cc = c_const_p2c()
    if a.design:
        cells, chars = geometry(TR0)
        write_grid(ROOT / "P2/E1B_MINI_GRID_DESIGN.csv", cells, TR0)
        write_grid(ROOT / "P2/E1B_CHAR_GRID_DESIGN.csv", chars, TR0)
        print("design written", [c["point_id"] for c in cells])
        return 0
    if a.power_draft:
        cells, _ = geometry(TR0)
        r = mc(cells, TR0, DRAFT_PARAMS, a.seed, a.n_band, a.n_pow, a.procs, cc)
        Path(a.out_json or ROOT / "P2/e1b_mini_power_draft.json").write_text(json.dumps(r, indent=1, ensure_ascii=False), encoding="utf-8")
        print(json.dumps(dict(k=r["k"], T1=r["T1"], power=r["power"], stop_const=r["stop_const"]), indent=1))
        return 0
    if a.finalize:
        Tr = json.load(open(a.tr_json, encoding="utf-8"))["period"]["Tr_us"]
        cells, chars = geometry(Tr)
        if a.char_only:
            write_grid(a.out_char, chars, Tr)
            print("CHAR grid at Tr=%.3f" % Tr)
            return 0
        params = json.load(open(a.params, encoding="utf-8"))
        r = mc(cells, Tr, params, a.seed, a.n_band, a.n_pow, a.procs, cc)
        extra = {p: {k: "%.7g" % v for k, v in d.items()} for p, d in r["cells"].items()}
        write_grid(a.out_grid, cells, Tr, extra)
        Path(a.out_json).write_text(json.dumps(r, indent=1, ensure_ascii=False), encoding="utf-8")
        print(json.dumps(dict(k=r["k"], T1=r["T1"], power=r["power"], stop_const=r["stop_const"]), indent=1))
        return 3 if r["stop_const"] else 0
    ap.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
