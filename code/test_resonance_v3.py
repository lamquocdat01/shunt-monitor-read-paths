#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""test_resonance_v3.py -- Topic 22 / P1c. Checks of code/resonance_v3.py.
1. W_b closed form == Fourier sum over m in bZ (independent route, 200000 harmonics).
2. Upper bound 1/(45 tau^2 b^4) holds for every b <= b_stop on random cells.
3. The S3b-R counterexamples (P1/s3br_check/out_A_summary.json, read only) are classified LOCKED (K_min < sqrt(N)/pi).
Usage: python code/test_resonance_v3.py --seed 22     Writes P1/p1c_resonance_test.json
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import resonance_v3 as rv  # noqa: E402
import t1b_v2  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC, TR, N = 68.10, 136.20, 441
KSTAR = math.sqrt(N) / math.pi


def wb_fourier(w, P, Tc, b, M=200000):
    j = np.arange(1, M // b + 1, dtype=float)
    m = j * b
    D, tau = w / P, Tc / P
    return float(np.sum(2 * (np.sin(np.pi * m * D) / (np.pi * m)) ** 2 * np.sinc(m * tau) ** 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    out = {}
    # 1 + 2
    maxrel, n1, viol, nb = 0.0, 0, 0, 0
    for _ in range(200):
        x = rng.uniform(0.05, 5.0)
        D = rng.uniform(0.02, 0.5)
        w = x * TC
        P = w / D
        for b in list(range(1, 25)) + [int(rng.integers(25, 400))]:
            wc = float(rv.weights(w, P, TC, [b])[0])
            wf = wb_fourier(w, P, TC, b)
            if wf > 1e-14:
                maxrel = max(maxrel, abs(wc / wf - 1))
                n1 += 1
        bs, s1, thr = rv.b_stop(w, P, TC, TR, N)
        bb = np.arange(1, bs + 1)
        W = rv.weights(w, P, TC, bb)
        U = rv.wb_upper(P, TC, bb)
        viol += int(np.sum(W > U * (1 + 1e-9)))
        nb += len(bb)
    out['wb_closed_vs_fourier'] = dict(n=n1, max_rel=maxrel, note='Fourier truncated at m <= 200000; residual is truncation')
    out['wb_upper_bound'] = dict(n_orders=nb, violations=viol)
    # 3
    s3br = json.loads((ROOT / 'P1' / 's3br_check' / 'out_A_summary.json').read_text(encoding='utf-8'))
    rows = []
    for r in s3br['counterexamples']:
        x, D, rho, ratio = r[0], r[1], r[2], r[3]
        w = x * TC
        P = TR / rho
        k3 = rv.k_min_v3(w, P, TC, TR, N)
        k2, ab2 = t1b_v2.k_min_v2(w, P)
        rows.append(dict(x=x, D=D, rho=rho, ratio=ratio, K_min_v2=k2, b_v2=ab2[1] if ab2 else None, K_min_v3=k3['K'], b_v3=k3['b'],
                         a_v3=k3['a'], b_stop=k3['b_stop'], locked_v3=bool(k3['K'] < KSTAR)))
    out['s3br_counterexamples'] = dict(n=len(rows), all_locked_v3=all(r['locked_v3'] for r in rows), max_K_v3=max(r['K_min_v3'] for r in rows), rows=rows)
    out['pass'] = bool(maxrel < 1e-3 and viol == 0 and out['s3br_counterexamples']['all_locked_v3'])
    (ROOT / 'P1' / 'p1c_resonance_test.json').write_text(json.dumps(out, indent=1), encoding='utf-8')
    print(json.dumps({k: (v if k != 's3br_counterexamples' else {kk: vv for kk, vv in v.items() if kk != 'rows'}) for k, v in out.items()}, indent=1))
    for r in rows:
        print('  x=%.1f rho=%.5f ratio=%.3f  v2: K=%.2f (b=%s)  v3: K=%.2f (a/b=%s/%s, b_stop=%d) locked=%s' % (
            r['x'], r['rho'], r['ratio'], r['K_min_v2'], r['b_v2'], r['K_min_v3'], r['a_v3'], r['b_v3'], r['b_stop'], r['locked_v3']))


if __name__ == '__main__':
    main()
