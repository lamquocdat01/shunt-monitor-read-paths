#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P2C R0 (khám phá, hậu nghiệm): R0a tái lập α; R0b khớp L, κ (và H4-b2: a cùng L) trên cửa sổ của ô đối chứng.
Ghi P2/p2c/r0.json. Usage: python code/p2c/p2c_r0.py --seed 22 [--half A|B]"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p2c_lib as L  # noqa: E402


def sse_table(runs, Ls, ks, shapes=None):
    """SSE[run, iL, ik] (hoặc [run, iL, ia] khi shapes là danh sách (a, tau), κ = ks[0]). Vector hoá theo L."""
    Ls = np.asarray(Ls, float)
    cols = [(k, None) for k in ks] if shapes is None else [(ks[0], sh) for sh in shapes]
    out = np.empty((len(runs), len(Ls), len(cols)))
    for ir, r in enumerate(runs):
        y = r.I[r.sel]
        s = r.t_fit[r.sel][None, :] - Ls[:, None] - r.Tr
        Ss = {}
        for j, (k, sh) in enumerate(cols):
            if sh not in Ss:
                Ss[sh] = r.S(s, sh)
            ov = r.S(s + k * r.Tr, sh) - Ss[sh]
            pred = r.I_off + (r.I_plat - r.I_off) * ov / (k * r.Tr)
            out[ir, :, j] = np.sum((y[None, :] - pred) ** 2, axis=1)
    return out


def argmin2(tab):
    i, j = np.unravel_index(np.argmin(tab), tab.shape)
    return int(i), int(j)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--half", default="", help="A: chỉ run 1–15; B: chỉ run 16–30 (kiểm chéo)")
    ap.add_argument("--cache", default=str(Path.home() / "AppData/Local/Temp/claude/s/679925926940/scratchpad/p2c_runs.pkl"))
    ap.add_argument("--nboot", type=int, default=200)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    t_start = time.time()
    runs = L.load_all(a.cache)
    out = {}
    # R0a
    d = np.array([r.alpha_recalc() - r.alpha for r in runs])
    out["R0a"] = dict(n=len(d), frac_le_2e5=float(np.mean(np.abs(d) <= 2e-5)), frac_le_1e4=float(np.mean(np.abs(d) <= 1e-4)),
                      max_abs=float(np.max(np.abs(d))), pass_plan=bool(np.mean(np.abs(d) <= 2e-5) >= 0.99))
    ctrl = [r for r in runs if r.pid not in L.FLOOR_CELLS]
    if a.half == "A":
        ctrl = [r for r in ctrl if r.run <= 15]
    elif a.half == "B":
        ctrl = [r for r in ctrl if r.run > 15]
    tr = float(np.median([r.Tr for r in runs]))
    # thô: L từ −T_r/2 tới T_r, bước 1 ms trên tập con, rồi 100 µs quanh cực tiểu (κ = 0,5)
    sub = ctrl[::10]
    Lc = np.arange(-tr / 2, tr, 1000.0)
    t1 = sse_table(sub, Lc, [0.5]).sum(axis=0)[:, 0]
    L0 = float(Lc[np.argmin(t1)])
    Lm = np.arange(L0 - 3000, L0 + 3000, 100.0)
    t2 = sse_table(ctrl, Lm, [0.5]).sum(axis=0)[:, 0]
    L1 = float(Lm[np.argmin(t2)])
    # mịn: L ± 1 ms bước 20 µs × κ 0,45–0,55 bước 0,0025
    Lf = np.arange(L1 - 1000, L1 + 1000.1, 20.0)
    kf = np.round(np.arange(0.45, 0.55001, 0.0025), 4)
    tab = sse_table(ctrl, Lf, kf)
    i, j = argmin2(tab.sum(axis=0))
    Lhat, khat = float(Lf[i]), float(kf[j])
    bl, bk = [], []
    for _ in range(a.nboot):
        ii = rng.integers(0, len(ctrl), len(ctrl))
        bi, bj = argmin2(tab[ii].sum(axis=0))
        bl.append(Lf[bi]); bk.append(kf[bj])
    edge = bool(i in (0, len(Lf) - 1) or j in (0, len(kf) - 1))
    out["R0b"] = dict(n_runs=len(ctrl), half=a.half, coarse_L0=L0, L1=L1, L_hat_us=Lhat, kappa_hat=khat,
                      L_ci95=[float(np.quantile(bl, 0.025)), float(np.quantile(bl, 0.975))],
                      kappa_ci95=[float(np.quantile(bk, 0.025)), float(np.quantile(bk, 0.975))], on_grid_edge=edge,
                      sse_min=float(tab.sum(axis=0)[i, j]), sse_default=float(sse_table(ctrl, [L.LAT_HOST], [0.5]).sum()),
                      rms_resid_mA=float(np.sqrt(tab.sum(axis=0)[i, j] / sum(int(r.sel.sum()) for r in ctrl))))
    # H4-b2: a (τ = 9,065 ms) cùng L, κ = κ̂
    av = np.round(np.arange(-0.10, 0.30001, 0.005), 4)
    La = np.arange(Lhat - 1500, Lhat + 1500.1, 20.0)
    tab4 = sse_table(ctrl, La, [khat], [(x, L.TAU_SRC_US) for x in av])
    i4, j4 = argmin2(tab4.sum(axis=0))
    ba = []
    for _ in range(a.nboot):
        ii = rng.integers(0, len(ctrl), len(ctrl))
        ba.append(av[argmin2(tab4[ii].sum(axis=0))[1]])
    out["H4_b2"] = dict(a_eff=float(av[j4]), L_us=float(La[i4]), a_ci95=[float(np.quantile(ba, 0.025)), float(np.quantile(ba, 0.975))],
                        on_grid_edge=bool(j4 in (0, len(av) - 1) or i4 in (0, len(La) - 1)),
                        sse_min=float(tab4.sum(axis=0)[i4, j4]), sse_a0=float(tab4.sum(axis=0)[:, list(av).index(0.0)].min()))
    out["elapsed_s"] = round(time.time() - t_start, 1)
    p = L.ROOT / "P2/p2c" / ("r0%s.json" % (("_" + a.half) if a.half else ""))
    p.parent.mkdir(exist_ok=True)
    p.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
