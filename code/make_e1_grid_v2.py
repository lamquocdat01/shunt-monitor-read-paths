#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_e1_grid_v2.py -- Topic 22 / P1b Viec 4. DRAFT E1 grid v2 (S3b C2, CP1 §4). Not frozen; PREREG P2 freezes it.

Cell roles
  main       x = w/Tc in {0.2, 0.5, 1, 1.5, 2, 3, 300 ms} x D in {5, 10, 25 %}, period nudged (<= 3 %) so that every
             low-order resonance has K_min >= sqrt(N)/pi ("unlocked", M1 of PROOF_CHECK)
  locked     P = Tr b / a exactly (K ~ 0), a odd: the largest predicted SD
  null       P = Tr b / a with a even: predicted SD ~ 0 (T1a(iv))
  kband      target K in {0.25 .. 1.5} around the strongest resonance: the predicted SD(K) curve
  multibeat  target K in {7, 10}
Targets use the NOMINAL Tr. In P2 the gap is recomputed from the measured Tr, and the analysis uses the K measured
from the CNVR timestamps of each run, never the target.

Acceptance interval: for each cell, 30 runs are drawn from the model (uniform load phase, exact window average over
N windows, Tr fixed at the target) and the sample SD is formed; repeated over >= 5 seeds. The 2.5-97.5 % quantiles of
SD_sample / SD_pred are the cell's pre-declared acceptance interval (measurement noise not yet included, P2 adds the
measured noise floor in quadrature).

Usage: python code/make_e1_grid_v2.py --seed 22 --n-seeds 5     Writes P1/E1_GRID_v2.csv, P1/e1_grid_v2_summary.json
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t1_model as tm  # noqa: E402
import make_e1_grid as g1  # noqa: E402   (thermal model reused unchanged)
from t1b_v2 import k_min, S  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC, TR, N = 68.10, 136.20, 441
RUNS, RUN_S, OVERHEAD = 30, 120.0, 1.15
KSTAR = math.sqrt(N) / math.pi
MIN_GAP, MAX_GAP, MAX_W = 1.0, 2000.0, 300.0


def sd_pred(w, P):
    return math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0.0)) / (w / P)


def acceptance(w, P, seeds, sets=2000):
    D = w / P
    sp = sd_pred(w, P)
    k = np.arange(N) * TR
    ratios, per_seed = [], []
    for s in seeds:
        rng = np.random.default_rng([s, int(w * 1000), int(P * 10)])
        r = []
        for i0 in range(0, sets, 200):
            ph = rng.random((200, RUNS))[..., None] * P + k
            eps = ((S(ph + TC, w, P) - S(ph, w, P)) / TC).mean(axis=2) / D - 1.0
            r.append(eps.std(axis=1, ddof=1) / sp if sp > 1e-9 else np.zeros(200))
        r = np.concatenate(r)
        ratios.append(r)
        per_seed.append((float(np.quantile(r, 0.025)), float(np.quantile(r, 0.975))))
    allr = np.concatenate(ratios)
    return float(np.quantile(allr, 0.025)), float(np.quantile(allr, 0.975)), per_seed


def nudge_unlocked(w, P0):
    for frac in sorted(np.linspace(-0.03, 0.03, 601), key=abs):
        P = P0 * (1 + frac)
        if P - w > MAX_GAP or P - w < MIN_GAP or w / P > 0.25 + 1e-12:
            continue
        Km, ab = k_min(w, P)
        if Km >= KSTAR:
            return P, frac, Km, ab
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--n-seeds', type=int, default=5)
    a = ap.parse_args()
    if a.n_seeds < 5:
        sys.exit('at least 5 seeds')
    seeds = [a.seed + i for i in range(a.n_seeds)]
    cells = []

    def add(pid, role, w, P, target_K=None, ab=None):
        D = w / P
        gap = P - w
        feas = MIN_GAP <= gap <= MAX_GAP and w <= MAX_W and D <= 0.25 + 1e-12
        Km, abm = k_min(w, P)
        row = dict(point_id=pid, role=role, w_ms=round(w, 3), x_w_over_Tc=round(w / TC, 4), D_actual_pct=round(100 * D, 4), gap_us=int(math.ceil(gap * 1e3 - 1e-6)),
                   P_ms=round(P, 4), rho=round(TR / P, 6), target_K=target_K, res_a=(ab or abm or (None, None))[0], res_b=(ab or abm or (None, None))[1],
                   K_min_nominal=round(Km, 3), runs=RUNS, feasible=int(feas))
        if feas:
            sp = sd_pred(w, P)
            e = 1e-4
            sp_tc = math.sqrt(max(tm.var_m1(w, P, TC * (1 + e), TR * (1 + e), N), 0.0)) / D
            dK = 0.05
            P_k = TR / (TR / P + dK / N)
            sp_k = math.sqrt(max(tm.var_m1(w, P_k, TC, TR, N), 0.0)) / (w / P_k)
            lo, hi, per = acceptance(w, P, seeds)
            row.update(sd_pred=round(sp, 6), dsd_dlnTc=round((sp_tc - sp) / e, 4), dsd_dK=round((sp_k - sp) / dK, 5),
                       accept_lo=round(lo, 4), accept_hi=round(hi, 4), accept_seed_lo=round(min(p[0] for p in per), 4), accept_seed_hi=round(max(p[1] for p in per), 4),
                       worst_rel_M3=round(tm.worst_rel_train(w, TC, TR), 4), sigma1_locked_bound=round(tm.sigma1_xD(w / TC, D) / D, 5))
        cells.append(row)
        print(pid, role, row.get('sd_pred'), row.get('accept_lo'), row.get('accept_hi'), 'feas', feas, flush=True)

    for D in (0.05, 0.10, 0.25):
        for x in (0.2, 0.5, 1.0, 1.5, 2.0, 3.0, MAX_W / TC):
            w = x * TC
            P0 = w / D
            r = nudge_unlocked(w, P0)
            if r is None:
                add('main_x%.3f_D%02d' % (x, round(100 * D)), 'main (infeasible)', w, P0)
            else:
                add('main_x%.3f_D%02d' % (x, round(100 * D)), 'main', w, r[0])
    for x, D, aa, bb in [(0.5, 0.25, 1, 1), (1.0, 0.25, 1, 2), (0.2, 0.10, 1, 1), (1.5, 0.25, 1, 3)]:
        P = TR * bb / aa
        add('locked_x%.2f_D%02d' % (x, round(100 * D)), 'locked', D * P, P, 0.0, (aa, bb))
    for x, D, aa, bb in [(0.35, 0.05, 2, 7), (0.7, 0.10, 2, 7)]:
        P = TR * bb / aa
        add('null_x%.2f_D%02d' % (x, round(100 * D)), 'null (a even)', x * TC, P, 0.0, (aa, bb))
    for (x, D, aa, bb, Ks) in [(0.5, 0.25, 1, 1, (0.25, 0.5, 0.75, 1.0, 1.25, 1.5)), (1.0, 0.25, 1, 2, (0.25, 0.5, 1.0, 1.5))]:
        w = D * TR * bb / aa
        for K in Ks:
            P = TR / ((aa - K / N) / bb)
            add('kband_x%.2f_D%02d_K%.2f' % (x, round(100 * D), K), 'kband', w, P, K, (aa, bb))
        for K in (7.0, 10.0):
            P = TR / ((aa - K / N) / bb)
            add('multi_x%.2f_D%02d_K%.0f' % (x, round(100 * D), K), 'multibeat', w, P, K, (aa, bb))
    with open(ROOT / 'P1' / 'E1_GRID_v2.csv', 'w', newline='', encoding='utf-8') as f:
        keys = ['point_id', 'role', 'w_ms', 'x_w_over_Tc', 'D_actual_pct', 'gap_us', 'P_ms', 'rho', 'target_K', 'res_a', 'res_b', 'K_min_nominal', 'runs', 'feasible',
                'sd_pred', 'accept_lo', 'accept_hi', 'accept_seed_lo', 'accept_seed_hi', 'dsd_dlnTc', 'dsd_dK', 'worst_rel_M3', 'sigma1_locked_bound']
        wr = csv.DictWriter(f, keys, restval='')
        wr.writeheader()
        wr.writerows(cells)
    feas = [c for c in cells if c['feasible']]
    th = g1.thermal()
    roles = {}
    for c in feas:
        roles[c['role']] = roles.get(c['role'], 0) + 1
    summ = dict(draft=True, seeds=seeds, N=N, K_unlock=KSTAR, runs=RUNS, run_s=RUN_S * OVERHEAD, overhead=OVERHEAD,
                n_cells=len(cells), n_feasible=len(feas), roles=roles, infeasible=[c['point_id'] for c in cells if not c['feasible']],
                machine_hours=len(feas) * RUNS * RUN_S * OVERHEAD / 3600, nights_8h=math.ceil(len(feas) * RUNS * RUN_S * OVERHEAD / 3600 / 8),
                allan_plan=dict(per_night_min=30, once_h=2, conversions_per_hour=int(3600e3 / TR)),
                accept_lo_min=min(c['accept_lo'] for c in feas if c['sd_pred'] > 1e-6), accept_hi_max=max(c['accept_hi'] for c in feas if c['sd_pred'] > 1e-6),
                max_abs_dsd_dlnTc=max(abs(c['dsd_dlnTc']) for c in feas), thermal_mid=[t for t in th if t['config'].startswith('1 x') and t['Rth_C_per_W'] == 40.0 and t['tau_s'] == 120.0 and t['D'] == 0.25][0],
                thermal_worst=max((t for t in th if t['config'].startswith('1 x')), key=lambda t: t['T_rise_max_C']))
    (ROOT / 'P1' / 'e1_grid_v2_summary.json').write_text(json.dumps(summ, indent=1), encoding='utf-8')
    print(json.dumps({k: v for k, v in summ.items() if not k.startswith('thermal')}, indent=1))


if __name__ == '__main__':
    main()
