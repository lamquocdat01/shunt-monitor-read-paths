#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""test_e1_host_p1c.py -- Topic 22 / P1c. Offline tests of the P1c host changes. No COM port is opened.
1. predicted_var_m2_from_starts on a periodic comb == t1_model.rvn (exact Model 2), several cells.
2. Drifting comb (linear Tr ramp): prediction from the drifting times vs a direct Monte Carlo of the estimator.
3. beats_v3 == resonance_v3.k_min_v3; and on the S3b-R counterexample rho = 5/9 (x = 0.2) beats (b <= 8) says unlocked,
   beats_v3 says locked.
4. The P1b host tests (test_e1_host.unit_tests / emulator_tests, unchanged) still pass with the edited run_point, and the
   new run_point columns (K_b_stop, sd_pred_m2_run) are present.
Usage: python code/test_e1_host_p1c.py --seed 22      Writes P1/e1_host_test_p1c.json (P1/e1_host_test.json is not touched)
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e1_host as eh  # noqa: E402
import resonance_v3 as rv  # noqa: E402
import t1_model as tm  # noqa: E402
import test_e1_host as t1h  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC, TR, N = 68.10, 136.20, 441
KSTAR = math.sqrt(N) / math.pi


def S_train(x, n, P, w):
    span = (n - 1) * P + w
    xc = np.clip(x, 0.0, span)
    q = np.minimum(np.floor(xc / P), n - 1)
    return q * w + np.minimum(xc - q * P, w)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    out = {}
    # 1 periodic comb
    rows = []
    for (w, P) in [(34.05, 136.2), (68.1, 1341.57), (13.62, 268.314), (23.835, 476.7), (34.05, 136.5095), (102.15, 2012.355)]:
        n = int(round(60000.0 / P))
        nw = int(math.ceil(((n - 1) * P + w + 2 * TR) / TR)) + 2
        starts = -TR - TC + np.arange(nw) * TR
        v_q = eh.predicted_var_m2_from_starts(starts, 0.0, P, w, n, TC, TR)
        v_x = tm.rvn(w, P, n, TC, TR)
        rows.append(dict(w=w, P=P, n=n, sd_quad=math.sqrt(v_q), sd_rvn=math.sqrt(max(v_x, 0)), rel=abs(math.sqrt(v_q) / math.sqrt(max(v_x, 1e-30)) - 1) if v_x > 1e-14 else abs(v_q - v_x)))
    out['periodic_vs_rvn'] = dict(rows=rows, max_rel=max(r['rel'] for r in rows if r['sd_rvn'] > 1e-7))
    # 2 drifting comb: Tr ramps by +-0.2 % over the run
    w, P = 34.05, 136.2
    n = int(round(60000.0 / P))
    nw = int(math.ceil(((n - 1) * P + w + 2 * TR) / TR)) + 4
    trk = TR * (1 - 0.002 + 0.004 * np.arange(nw) / (nw - 1))
    starts = -TR - TC + np.concatenate([[0.0], np.cumsum(trk[:-1])])
    v_pred = eh.predicted_var_m2_from_starts(starts, 0.0, P, w, n, TC, TR)
    th = rng.uniform(0, TR, 40000)
    u = starts[None, :] + th[:, None]
    r = (TR / TC) * np.sum(S_train(u + TC, n, P, w) - S_train(u, n, P, w), axis=1) / (n * w) - 1
    out['drifting'] = dict(sd_pred=math.sqrt(v_pred), sd_mc=float(r.std(ddof=1)), z=float((r.var(ddof=1) - v_pred) / (r.var(ddof=1) * math.sqrt(2 / (len(r) - 1)))),
                           sd_periodic=math.sqrt(tm.rvn(w, P, n, TC, TR)))
    # 3 beats_v3
    w = 0.2 * TC
    P = TR / 0.55557
    b2 = eh.beats(TR * 1e3, P * 1e3, N)
    b3 = eh.beats_v3(TR * 1e3, P * 1e3, w * 1e3, TC * 1e3, N)
    k3 = rv.k_min_v3(w, P, TC, TR, N)
    out['beats'] = dict(old=b2, new=b3, same_as_k_min_v3=bool(abs(b3['K'] - k3['K']) < 1e-9 and b3['b'] == k3['b']),
                        old_unlocked=bool(b2['K'] >= KSTAR), new_locked=bool(b3['K'] < KSTAR))
    # 4 P1b tests, unchanged functions, edited run_point
    u1 = t1h.unit_tests(a.seed)
    e1 = t1h.emulator_tests(a.seed)
    newcols = all(('K_b_stop' in r and 'sd_pred_m2_run' in r) for r in e1['run_point_rows'])
    out['p1b_unit_pass'] = bool(u1['pass'])
    out['p1b_emulator_pass'] = bool(e1['pass'])
    out['run_point_new_columns'] = bool(newcols)
    out['run_point_rows'] = [{k: rr.get(k) for k in ('alpha_I_m3', 'Tr_us', 'K', 'res_a', 'res_b', 'K_b_stop', 'sd_pred_m2_run', 'n_windows_m3')} for rr in e1['run_point_rows']]
    out['pass'] = bool(out['periodic_vs_rvn']['max_rel'] < 1e-3 and abs(out['drifting']['z']) < 4 and out['beats']['same_as_k_min_v3']
                       and out['beats']['old_unlocked'] and out['beats']['new_locked'] and u1['pass'] and e1['pass'] and newcols)
    (ROOT / 'P1' / 'e1_host_test_p1c.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8')
    print(json.dumps({k: v for k, v in out.items() if k not in ('run_point_rows',)}, indent=1, default=float)[:4000])
    for rr in out['run_point_rows']:
        print(rr)
    print('PASS' if out['pass'] else 'FAIL')
    return 0 if out['pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
