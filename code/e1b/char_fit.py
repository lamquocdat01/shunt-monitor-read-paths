# -*- coding: utf-8 -*-
"""char_fit.py — Đề tài 22, mini-E1b: khớp dạng xung từ phép đo đặc trưng CHAR (FLOOR_TERM_22 §3; CP2c2 QĐ 2, 5).
Khớp cấp cửa sổ (L, κ, a, τ) theo bình phương tối thiểu trên dòng từng cửa sổ của các run CHAR hợp lệ (§10), lưới thô
rồi lưới mịn (a bước 0,0025; τ bước 250 µs; κ bước 0,00025; L bước 10 µs), bootstrap 200 lượt theo run; u_norm = SD
(ddof 1) của J_i = trung vị(I cửa sổ nằm trọn trong xung, bắt đầu ≥ 30 ms sau sườn lên)/I_plat − 1 ở ô CHAR chính.
Tiêu chí hợp lệ (định trước, PREREG mini-E1b §6): κ̂ ∈ [0,49925; 0,50075]; a, τ không ở biên lưới toàn cục;
a·τ của hai ô CHAR khớp trong 2u. Ghi floor_params.json; mã thoát 0 hợp lệ, 2 không hợp lệ.
Usage: python code/e1b/char_fit.py --char-dir P2/e1b/char --grid P2/e1b/E1B_CHAR_GRID.csv --out P2/e1b/floor_params.json --seed 23"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "code" / "p2c"))
import p2c_lib as PL  # noqa: E402
import e1_campaign as EC  # noqa: E402

L0 = 743.0
A_BOUNDS, TAU_BOUNDS = (0.0, 0.20), (1000.0, 13000.0)
KAPPA_OK = (0.49925, 0.50075)
COARSE = dict(L=np.arange(-1500, 1500.1, 50.0), k=[0.499, 0.4995, 0.5, 0.5005, 0.501],
              a=np.round(np.arange(0.0, 0.2001, 0.02), 4), t=[1000.0, 2000.0, 3000.0, 4500.0, 6000.0, 8000.0, 10000.0, 13000.0])
FINE_STEP = dict(L=10.0, k=0.00025, a=0.0025, t=250.0)
FINE_HALF = dict(L=10, k=2, a=6, t=4)          # số bước mỗi phía


def sse_table(r, Ls, combos):
    y = r.I[r.sel]
    s = r.t_fit[r.sel][None, :] - np.asarray(Ls)[:, None] - r.Tr
    out = np.empty((len(Ls), len(combos)))
    for j, (k, a, t) in enumerate(combos):
        sh = None if a <= 0 else (a, t)
        ov = r.S(s + k * r.Tr, sh) - r.S(s, sh)
        pred = r.I_off + (r.I_plat - r.I_off) * ov / (k * r.Tr)
        out[:, j] = np.sum((y[None, :] - pred) ** 2, axis=1)
    return out


def fit_cell(runs, rng, n_boot=200):
    combos = [(k, a, t) for k in COARSE["k"] for a in COARSE["a"] for t in COARSE["t"]]
    Ls = L0 + COARSE["L"]
    T = np.array([sse_table(r, Ls, combos) for r in runs]).sum(axis=0)
    i, j = np.unravel_index(np.argmin(T), T.shape)
    c = dict(L=Ls[i], k=combos[j][0], a=combos[j][1], t=combos[j][2])
    for _ in range(4):                                   # lưới mịn, dời tâm nếu nghiệm ở mép lưới mịn
        ax = {}
        for p in ("L", "k", "a", "t"):
            v = c[p] + FINE_STEP[p] * np.arange(-FINE_HALF[p], FINE_HALF[p] + 1)
            if p == "a":
                v = v[(v >= A_BOUNDS[0]) & (v <= A_BOUNDS[1])]
            if p == "t":
                v = v[(v >= TAU_BOUNDS[0]) & (v <= TAU_BOUNDS[1])]
            ax[p] = np.round(v, 6)
        combos = [(k, a, t) for k in ax["k"] for a in ax["a"] for t in ax["t"]]
        tabs = np.array([sse_table(r, ax["L"], combos) for r in runs])
        T = tabs.sum(axis=0)
        i, j = np.unravel_index(np.argmin(T), T.shape)
        new = dict(L=float(ax["L"][i]), k=combos[j][0], a=combos[j][1], t=combos[j][2])
        edge = [p for p in ("L", "k", "a", "t") if new[p] in (ax[p][0], ax[p][-1])
                and not (p == "a" and new[p] in A_BOUNDS) and not (p == "t" and new[p] in TAU_BOUNDS)]
        c = new
        if not edge:
            break
    boots = []
    for _ in range(n_boot):
        ii = rng.integers(0, len(runs), len(runs))
        Tb = tabs[ii].sum(axis=0)
        bi, bj = np.unravel_index(np.argmin(Tb), Tb.shape)
        boots.append([float(ax["L"][bi]), *map(float, combos[bj])])
    boots = np.array(boots)
    rect = np.array([sse_table(r, [c["L"]], [(0.5, 0.0, 1.0)]) for r in runs]).sum()
    nwin = int(sum(r.sel.sum() for r in runs))
    q = lambda col: [float(np.quantile(boots[:, col], 0.025)), float(np.quantile(boots[:, col], 0.975))]
    at = boots[:, 2] * boots[:, 3]
    u_at = max(float(np.std(at, ddof=1)), math.hypot(FINE_STEP["a"] * c["t"], c["a"] * FINE_STEP["t"]) / math.sqrt(12))
    return dict(L=c["L"], kappa=c["k"], a=c["a"], tau_us=c["t"], sse=float(T[i, j]), sse_rect_k05=float(rect), n_windows=nwin,
                rms_resid_mA=math.sqrt(float(T[i, j]) / nwin), rms_resid_rect_mA=math.sqrt(float(rect) / nwin),
                ci95=dict(L=q(0), kappa=q(1), a=q(2), tau_us=q(3)), a_tau=c["a"] * c["t"], u_a_tau=u_at,
                at_global_bound=dict(a=bool(c["a"] in A_BOUNDS), tau=bool(c["t"] in TAU_BOUNDS)),
                fine_edge_unresolved=bool(edge), boot=boots[:, 2:4].tolist(), n_runs=len(runs))


def J_values(runs, L, k):
    out = []
    for r in runs:
        s = r.starts(L); e = s + k * r.Tr
        j = np.floor((s - r.t0) / r.P); rise = r.t0 + j * r.P
        inside = r.sel & (j >= 0) & (j < r.n) & (s >= rise + 30000) & (e <= rise + r.w)
        if inside.sum() >= 3:
            out.append(float(np.median(r.I[inside]) / r.I_plat - 1))
    return out


def load_runs(char_dir, pid):
    rows = [r for r in csv.DictReader(open(Path(char_dir) / "runs.csv", encoding="utf-8")) if r["point_id"] == pid]
    valid, exc = EC.classify_cell(rows)
    runs = []
    for r in valid:
        z = np.load(Path(char_dir) / "raw" / ("%s_r%02d.npz" % (pid, int(r["run"]))))
        runs.append(PL.Run(r, z))
    return runs, len(exc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--char-dir", required=True)
    ap.add_argument("--grid", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=23)
    ap.add_argument("--n-boot", type=int, default=200)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    g = list(csv.DictReader(open(a.grid, encoding="utf-8")))
    main_id = next(r["point_id"] for r in g if r["role"] == "char_main")
    cross_id = next(r["point_id"] for r in g if r["role"] == "char_cross")
    res = {}
    for pid in (main_id, cross_id):
        runs, nexc = load_runs(a.char_dir, pid)
        if len(runs) < 5:
            res[pid] = dict(error="quá ít run hợp lệ (%d)" % len(runs), n_excluded=nexc)
            continue
        f = fit_cell(runs, rng, a.n_boot)
        f["n_excluded"] = nexc
        if pid == main_id:
            J = J_values(runs, f["L"], f["kappa"])
            f["J"] = J
            f["u_norm"] = float(np.std(J, ddof=1)) if len(J) >= 3 else float("nan")
            f["J_mean"] = float(np.mean(J)) if J else float("nan")
        res[pid] = f
        print("%s: L=%.0f κ=%.5f a=%.4f τ=%.0f µs rms %.3f (rect %.3f) mA, n=%d" % (
            pid, f["L"], f["kappa"], f["a"], f["tau_us"], f["rms_resid_mA"], f["rms_resid_rect_mA"], f["n_runs"]), flush=True)
    m, x = res.get(main_id, {}), res.get(cross_id, {})
    chk = {}
    if "error" in m or "error" in x:
        chk = dict(enough_runs=False)
    else:
        chk = dict(enough_runs=True,
                   kappa_in_range=bool(KAPPA_OK[0] <= m["kappa"] <= KAPPA_OK[1]),
                   a_tau_not_at_bound=bool(not m["at_global_bound"]["a"] and not m["at_global_bound"]["tau"]),
                   fine_grid_resolved=bool(not m["fine_edge_unresolved"]),
                   a_tau_cross_agree=bool(abs(m["a_tau"] - x["a_tau"]) <= 2 * math.hypot(m["u_a_tau"], x["u_a_tau"])),
                   u_norm_finite=bool(math.isfinite(m.get("u_norm", float("nan")))),
                   a_tau_diff=float(m["a_tau"] - x["a_tau"]), a_tau_2u=float(2 * math.hypot(m["u_a_tau"], x["u_a_tau"])))
    valid = bool(chk and all(v for k, v in chk.items() if isinstance(v, bool)))
    out = dict(source="CHAR (cấp cửa sổ, chính monitor)", main=main_id, cross=cross_id, valid=valid, checks=chk,
               a=m.get("a"), tau_us=m.get("tau_us"), kappa_hat=m.get("kappa"), L=m.get("L"), u_norm=m.get("u_norm"),
               u_norm_df=(len(m.get("J", [])) - 1) if m.get("J") else None, boot=m.get("boot"),
               a_step=FINE_STEP["a"], tau_step=FINE_STEP["t"], kappa_used=0.5, kappa_typeB_half=0.00075,
               fits={k: {kk: vv for kk, vv in v.items() if kk != "boot"} for k, v in res.items()},
               p2c_reference=dict(a=0.08, tau_us=4500.0, kappa=0.5, L=743.0, u_norm=0.00084), seed=a.seed)
    tmp = Path(a.out).with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    tmp.replace(a.out)
    print("CHAR", "HỢP LỆ" if valid else "KHÔNG HỢP LỆ", json.dumps(chk, ensure_ascii=False))
    return 0 if valid else 2


if __name__ == "__main__":
    sys.exit(main())
