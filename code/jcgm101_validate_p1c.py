#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""jcgm101_validate_p1c.py -- Topic 22 / P1c (R-m2, R-m3). JCGM 101:2008 clause 8 validation of the GUM uncertainty
framework (GUF) for delta_alias, on the 10 rows of THEORY_22_v2 §6.2, for Model 1 (N = 441) and Model 2 (n = round(60 s/P)).

Clause numbers checked against the full text (BIPM PDF JCGM_101_2008_E.pdf, sha256 6d8548af...8fa20, fetched 07-11-2026):
  3.15 probabilistically symmetric coverage interval; 3.16 shortest coverage interval; 3.20 numerical tolerance;
  5.10.1 b), c), NOTE 2, NOTE 3 (uniqueness of coverage intervals / of the shortest interval);
  5.7.2 c) and NOTE 4 (dominant non-Gaussian input); 7.9.2 numerical tolerance delta = 1/2 10^l for u(y) = c 10^l,
  c an ndig-digit integer; 8.1.2-8.1.3 comparison, d_low = |y - U_p - y_low| (19), d_high = |y + U_p - y_high| (20),
  GUF validated if both <= delta; 8.2 MCM for validation should be run with tolerance delta/5.
GUF here: y = 0 (estimate under (U)), u(y) = exact SD, U_p = 1.96 u(y) (Gaussian, p = 0.95). MCM: probabilistically
symmetric 95 % interval from >= 1e5 draws x 3 seeds. ndig = 2.
Usage: python code/jcgm101_validate_p1c.py --seed 22 --n-seeds 3 --draws 100000      Writes P1/p1c_jcgm101_check.json
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_e1_grid_v3 as g3  # noqa: E402
import t1_model as tm  # noqa: E402
import t1b_v2 as tb  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC, TR, N = 68.10, 136.20, 441
ROWS = [('x0.5_D25', 0.0), ('x0.5_D25', 0.5), ('x1_D25', 0.0), ('x1_D25', 0.5), ('x1_D25', 7.0), ('x0.2_D10', 0.0), ('x0.2_D10', 0.5),
        ('x1.5_D25', 0.0), ('x1.5_D25', 0.5), ('x1.5_D25', 7.0)]


def tol(u, ndig=2):
    if u <= 0:
        return 0.0
    ell = math.floor(math.log10(u)) - (ndig - 1)
    return 0.5 * 10 ** ell


def shortest_half(x, p=0.95):
    xs = np.sort(x)
    k = int(math.ceil(p * len(xs)))
    wd = xs[k - 1:] - xs[:len(xs) - k + 1]
    return float(wd.min()) / 2


def assess(samples, u):
    lo_s = [float(np.quantile(s, 0.025)) for s in samples]
    hi_s = [float(np.quantile(s, 0.975)) for s in samples]
    allx = np.concatenate(samples)
    ylo, yhi = float(np.quantile(allx, 0.025)), float(np.quantile(allx, 0.975))
    Up = 1.96 * u
    d = tol(u)
    dlow, dhigh = abs(0 - Up - ylo), abs(0 + Up - yhi)
    spread = max(max(lo_s) - min(lo_s), max(hi_s) - min(hi_s))
    return dict(u=u, Up=Up, delta=d, y_low=ylo, y_high=yhi, d_low=dlow, d_high=dhigh, validated=bool(dlow <= d and dhigh <= d),
                mcm_seed_spread=spread, mcm_meets_delta_over_5=bool(spread <= d / 5), half_shortest_over_u=shortest_half(allx) / u if u > 0 else None,
                half_symmetric_over_u=(yhi - ylo) / 2 / u if u > 0 else None, cover_2u=float(np.mean(np.abs(allx) <= 2 * u)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--n-seeds', type=int, default=3)
    ap.add_argument('--draws', type=int, default=100000)
    a = ap.parse_args()
    cells = {c['name']: c for c in tb.CELLS}
    out = []
    for name, K in ROWS:
        c = cells[name]
        w, P = tb.p_of_k(c, K)
        D = w / P
        n = int(round(60000.0 / P))
        u1 = math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0.0)) / D
        u2 = math.sqrt(max(tm.rvn(w, P, n, TC, TR), 0.0))
        s1, s2 = [], []
        for s in range(a.n_seeds):
            rng = np.random.default_rng([a.seed + s, 31, int(P * 1000)])
            s1.append(tb.eps_mc(rng, w, P, a.draws) / D)
            s2.append(g3.r_draws(rng, n, P, w, a.draws))
        r = dict(cell=name, K=K, w=w, P=P, n=n, model1=assess(s1, u1), model2=assess(s2, u2))
        out.append(r)
        for m in ('model1', 'model2'):
            q = r[m]
            print('%-9s K=%4.2f %s u=%.4f delta=%.1e GUF [%+.4f;%+.4f] MCM [%+.4f;%+.4f] d_low=%.4f d_high=%.4f validated=%s half_short/u=%.2f half_sym/u=%.2f spread=%.1e' % (
                name, K, m, q['u'], q['delta'], -q['Up'], q['Up'], q['y_low'], q['y_high'], q['d_low'], q['d_high'], q['validated'],
                q['half_shortest_over_u'] or 0, q['half_symmetric_over_u'] or 0, q['mcm_seed_spread']))
    summ = dict(n_rows=len(out), n_validated_m1=sum(r['model1']['validated'] for r in out), n_validated_m2=sum(r['model2']['validated'] for r in out),
                half_short_range_m2=[min(r['model2']['half_shortest_over_u'] for r in out), max(r['model2']['half_shortest_over_u'] for r in out)],
                half_short_range_m1=[min(r['model1']['half_shortest_over_u'] for r in out), max(r['model1']['half_shortest_over_u'] for r in out)],
                source=dict(doc='JCGM 101:2008', url='https://www.bipm.org/documents/20126/2071204/JCGM_101_2008_E.pdf',
                            sha256='6d8548af875df112dfc5cf14eb974f5544341f4a31cbbdfc19fc5ed155d8fa20',
                            clauses_verified=['3.15', '3.16', '3.20', '5.10.1 b) c) NOTE 2 NOTE 3', '5.7.2 c)', '5.7.2 NOTE 4', '7.9.2', '8.1.2', '8.1.3 (19) (20)', '8.2']))
    (ROOT / 'P1' / 'p1c_jcgm101_check.json').write_text(json.dumps(dict(rows=out, summary=summ, seed=a.seed, n_seeds=a.n_seeds, draws=a.draws), indent=1), encoding='utf-8')
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
