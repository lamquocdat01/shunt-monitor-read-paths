#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sweep_unlock_v3.py -- Topic 22 / P1c, R-M1 acceptance. Re-runs the two sweeps of S3b-R with the corrected resonance set
(resonance_v3.k_min_v3) and the exact Model-1 variance (t1_model.var_m1, Bernoulli form, no Fourier truncation).

  grid sweep   : P in P0 (1 +- 5 %), 4001 points, around each of the 37 feasible cells of P1/E1_GRID_v2.csv (same as S3b-R A.1)
  global sweep : x in {0.2, 0.5, 1, 1.5, 2, 3, 4.405}, D from 0.5 to 0.02, 20001 log-spaced P per x (same as S3b-R A.2b)
  ratio        = SD(eps_N) / (sigma1 / sqrt N)        (rule 0 / DR2 of THEORY_22_v3 §4.3)
  Model 2 info : on the grid sweep, also SD(r_n)/(sigma1/(D sqrt N)) with n = round(60 s / P) (host formula).
Acceptance (CP1c §1, PROMPT_22_P1C Viec 1): 0 counterexamples (unlocked and ratio > 1) and max ratio <= 0.89 on both sweeps.
Deterministic (no random numbers); --seed is accepted and recorded only for the uniform CLI of P1c.
Usage: python code/sweep_unlock_v3.py --seed 22      Writes P1/p1c_unlock_sweep.json
"""
import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import resonance_v3 as rv  # noqa: E402
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC, TR, N = 68.10, 136.20, 441
KSTAR = math.sqrt(N) / math.pi
BINS = [(0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, KSTAR), (KSTAR, 10), (10, 20), (20, math.inf)]


def point(w, P, m2=False):
    s1 = tm.sigma1_sq(w, P, TC)
    if s1 <= 1e-30:
        return None
    v = tm.var_m1(w, P, TC, TR, N)
    r = math.sqrt(max(v, 0.0)) / math.sqrt(s1 / N)
    k = rv.k_min_v3(w, P, TC, TR, N)
    out = dict(P=P, rho=TR / P, x=w / TC, D=w / P, ratio=r, K=k['K'], a=k['a'], b=k['b'], b_stop=k['b_stop'])
    if m2:
        n = max(1, int(round(60000.0 / P)))
        v2 = tm.rvn(w, P, n, TC, TR)
        out['ratio_m2'] = math.sqrt(max(v2, 0.0)) / (math.sqrt(s1) / ((w / P) * math.sqrt(N)))
        out['n'] = n
    return out


def summarise(pts, key='ratio'):
    unl = [p for p in pts if p['K'] >= KSTAR]
    lck = [p for p in pts if p['K'] < KSTAR]
    bad = [p for p in unl if p[key] > 1]
    bins = []
    for lo, hi in BINS:
        sel = [p[key] for p in pts if lo <= p['K'] < hi]
        if sel:
            bins.append(dict(K_lo=lo, K_hi=hi, n=len(sel), max_ratio=max(sel), mean_ratio=float(np.mean(sel))))
    top = sorted(unl, key=lambda p: -p[key])[:10]
    return dict(n=len(pts), n_unlocked=len(unl), n_locked=len(lck), max_ratio_unlocked=max((p[key] for p in unl), default=float('nan')),
                max_ratio_locked=max((p[key] for p in lck), default=float('nan')), n_counterexamples=len(bad), counterexamples=bad[:50],
                bins=bins, top_unlocked=top)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--npts', type=int, default=4001)
    ap.add_argument('--nglob', type=int, default=20001)
    a = ap.parse_args()
    t0 = time.time()
    grid = [r for r in csv.DictReader(open(ROOT / 'P1' / 'E1_GRID_v2.csv', encoding='utf-8')) if r['feasible'] == '1']
    gpts, per_cell = [], []
    for g in grid:
        w, P0 = float(g['w_ms']), float(g['P_ms'])
        cp = [q for q in (point(w, P, m2=True) for P in P0 * np.linspace(0.95, 1.05, a.npts)) if q is not None]
        for q in cp:
            q['cell'] = g['point_id']
        gpts += cp
        u = [q for q in cp if q['K'] >= KSTAR]
        per_cell.append(dict(cell=g['point_id'], n=len(cp), n_unlocked=len(u), max_ratio_unlocked=max((q['ratio'] for q in u), default=None),
                             max_ratio_m2_unlocked=max((q['ratio_m2'] for q in u), default=None)))
        print('%-24s unlocked %4d/%d  max ratio M1 %.4f  M2 %.4f' % (g['point_id'], len(u), len(cp), per_cell[-1]['max_ratio_unlocked'] or float('nan'),
                                                                   per_cell[-1]['max_ratio_m2_unlocked'] or float('nan')), flush=True)
    gs = summarise(gpts)
    gs2 = summarise(gpts, 'ratio_m2')
    print('GRID  M1: n %d unlocked %d max %.4f counterexamples %d | M2 max %.4f counterexamples %d' % (
        gs['n'], gs['n_unlocked'], gs['max_ratio_unlocked'], gs['n_counterexamples'], gs2['max_ratio_unlocked'], gs2['n_counterexamples']), flush=True)
    glob, per_x = [], []
    for x in [0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 4.405]:
        w = x * TC
        Ps = np.exp(np.linspace(np.log(w / 0.5), np.log(w / 0.02), a.nglob))
        xp = [q for q in (point(w, P) for P in Ps) if q is not None]
        glob += xp
        s = summarise(xp)
        per_x.append(dict(x=x, n=s['n'], n_unlocked=s['n_unlocked'], max_ratio_unlocked=s['max_ratio_unlocked'], n_counterexamples=s['n_counterexamples'],
                          max_ratio_locked=s['max_ratio_locked']))
        print('x=%.3f unlocked %5d/%d max %.4f counterexamples %d' % (x, s['n_unlocked'], s['n'], s['max_ratio_unlocked'], s['n_counterexamples']), flush=True)
    gl = summarise(glob)
    print('GLOBAL: n %d unlocked %d max %.4f counterexamples %d' % (gl['n'], gl['n_unlocked'], gl['max_ratio_unlocked'], gl['n_counterexamples']))
    out = dict(seed=a.seed, deterministic=True, N=N, K_unlock=KSTAR, definition='resonance_v3.k_min_v3: W_b >= sigma1^2/(4N), b <= max(64, 16/rho, b_bound)',
               grid=dict(per_cell=per_cell, m1=gs, m2=gs2), glob=dict(per_x=per_x, m1=gl),
               accept=dict(grid_ok=bool(gs['n_counterexamples'] == 0 and gs['max_ratio_unlocked'] <= 0.89),
                           global_ok=bool(gl['n_counterexamples'] == 0 and gl['max_ratio_unlocked'] <= 0.89)),
               runtime_s=round(time.time() - t0, 1))
    (ROOT / 'P1' / 'p1c_unlock_sweep.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
    print('accept', out['accept'], 'runtime', out['runtime_s'])


if __name__ == '__main__':
    main()
