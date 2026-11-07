#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""t1_sim_check.py -- Topic 22 / P1. Does T1 reproduce results_22/SIMULATED_aliasing_error.json?

That file is the output of a synthetic instrument in code/aliasing_matrix.py --dry-run. It is NOT a
measurement and must not be cited. Agreement here checks code against code, nothing more.

Prediction, deterministic: the simulator fires n pulses of the mean delivered width at 0.5 s + j (w_cmd + 200) ms and
reads a boxcar of Tc every Tr starting at t = 0, so rel = (Tr/Tc) * overlap / (n w) - 1 at that one phase.
Ensemble: the same train over a uniform read phase, SD from tm.rvn.
Simulator noise on E, per sample: Gaussian 0.5 mW + rounding to a 2 mW LSB, summed over the samples.
The file is read only. No RNG.  Writes P1/t1_sim_check.json.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / 'results_22' / 'SIMULATED_aliasing_error.json'


def S(t, w, P):
    q = np.floor(t / P)
    return q * w + np.minimum(t - q * P, w)


def main():
    d = json.loads(SRC.read_text(encoding='utf-8'))
    assert d['simulated'] is True
    Tc, Tr = d['instrument']['hw_integration_ms'], d['instrument']['read_period_ms']
    gap = d['design']['gap_ms']
    reps = d['design']['reps']
    out = []
    for c in d['cells']:
        wc, w, ns = c['width_ms_commanded'], c['width_ms_measured_mean'], c['n_samples']
        P = wc + gap
        Sp = (reps - 1) * P + w
        k = np.arange(ns)
        ta = k * Tr - 500.0
        tb = ta + Tc
        ov = S(np.clip(tb, 0, Sp), w, P) - S(np.clip(ta, 0, Sp), w, P)
        pred = (Tr / Tc) * ov.sum() / (reps * w) - 1
        sim = c['rel_error']
        p_w = (d['load']['v_load'] ** 2 / d['load']['r_ohm']) * 1e3  # mW
        u_sample = math.sqrt(0.5 ** 2 + 2.0 ** 2 / 12)
        u_noise = u_sample * math.sqrt(ns) * (Tr * 1e-3) / c['E_true_total_mJ']
        sd_ens = math.sqrt(tm.rvn(w, P, reps, Tc, Tr))
        out.append(dict(w_ms=wc, x=round(w / Tc, 4), sim_rel_error=round(sim, 5), T1_rel_error_at_sim_phase=round(float(pred), 5), diff=round(float(sim - pred), 5),
                        u_simulator_noise=round(u_noise, 5), diff_over_u=round(float((sim - pred) / u_noise), 2),
                        T1_sd_over_phase=round(sd_ens, 5), sim_over_sd=round(sim / sd_ens, 2) if sd_ens else None,
                        worst_bound=round(tm.worst_rel_train(w, Tc, Tr), 4), within_worst=abs(sim) <= tm.worst_rel_train(w, Tc, Tr) + 3 * u_noise, p_on_mW=p_w))
    summary = dict(simulated_source=True, warning='code versus code; the source file is a synthetic instrument, never a measurement',
                   Tc_ms=Tc, Tr_ms=Tr, cells=out, n=len(out), n_within_3u=sum(abs(c['diff_over_u']) <= 3 for c in out),
                   max_abs_diff=max(abs(c['diff']) for c in out), max_abs_diff_over_u=max(abs(c['diff_over_u']) for c in out),
                   n_within_worst=sum(c['within_worst'] for c in out))
    (ROOT / 'P1' / 't1_sim_check.json').write_text(json.dumps(summary, indent=1), encoding='utf-8')
    for c in out:
        print(c)
    print({k: v for k, v in summary.items() if k != 'cells'})


if __name__ == '__main__':
    main()
