#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_e1_grid_v3.py -- Topic 22 / P1c (fix R-M2 of P1/PROOF_CHECK_22_R.md, CP1c §3). E1 grid v3, criteria in MODEL 2.

E1 measures alpha_I with the Model-2 estimator (every window counted, e1_host.alpha_I_m3). v2 scored it with Model-1
predictions. v3 recomputes every cell for the train the host will actually run:
  w_us = round(w), gap_us (integer, from v2), P = (w_us + gap_us)/1000 ms, n = round(60 s / P)   (b2_ratio_protocol.run_point)
  windows: free-running comb, period Tr, length Tc = Tr/2, uniform phase; all windows touching the train are counted.

Per cell
  sd_pred_M1    Model 1 (v2 quantity, N = 441), kept for comparison only
  sd_pred_M2    sqrt(RV_n) from the Fourier closed form of P1/s3b_check/common.py (S3b #16, read-only import), Q = 200000
  sd_M2_exact   sqrt(t1_model.rvn) (Bernoulli form, P1) -- third route
  sd_M2_mc      Monte Carlo of r_n, windows over the finite train (S_train), >= 1e5 draws x 3 seeds; |mc/closed - 1| > 1 %
                stops the cell (column stop_cell = 1)
  host check    e1_host.alpha_I_m3 on synthetic CNVR data equals the vectorised r_n draw for draw (max abs diff)
  lo/hi_accept  2.5-97.5 % quantiles of SD_obs / SD_pred over 30-run campaigns drawn from Model 2 with
                (i) noise: per-window current noise sigma_conv (ASSUMED 1 LSB = 10 uV; P2 replaces it by the off-phase
                    dispersion, --sigma-conv-uv), Ioff and Iplat means from 30 s phases;
                (ii) u(Tr), P2 convention: the prediction is made at the measured value (here: the design point),
                    SD_pred^2 = V(rho_hat) + SD_noise^2, and each run's TRUE comb is Tr_i = Tr (1 + u_rel Z_i), Tc_i = Tr_i/2,
                    u_rel from the CNVR regression (jitter ASSUMED 715 us rms, the emulator value, --jitter-us) and u(P)
                    from the 1 us span resolution.
  discriminating  the Model-2 acceptance band for SD_obs is disjoint from the 30-run band of BOTH naive rules:
                  iid rule  SD = sigma1 / (D sqrt(N_w)), N_w = n P / Tr;  rectangular rule  SD = R / sqrt 3, R = Bound 1;
                  naive bands are Gaussian chi(29) bands around sqrt(SD_h^2 + SD_noise^2).
Global rule: an independent Monte Carlo of the whole grid (fresh seeds) gives the count of cells outside their band;
  k_allowed = smallest k with P(count > k) <= 0.02.
Usage: python code/make_e1_grid_v3.py --seed 22 --n-seeds 3     Writes P1/E1_GRID_v3.csv, P1/e1_grid_v3_summary.json

make_e1_grid_final.py (P2A Viec 5, 04-12-2026): copy of v3 with measured rig values as arguments:
  --tr-ms (measured CNVR period; Tc = Tr/2), --i-on-a (measured plateau current), --off-s/--plat-s (host phases),
  cell geometry of v2 SCALED by Tr_meas/136.20 (keeps x = w/Tc and rho = Tr/P), outputs to --out-dir (P2), --tag.
"""
import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e1_host as eh  # noqa: E402
import resonance_v3 as rv  # noqa: E402
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'P1' / 's3b_check'))
import common as s3b  # noqa: E402  (S3b reviewer's code, read-only use of RV_n_fourier)

TC, TR, N = 68.10, 136.20, 441
KSTAR = math.sqrt(N) / math.pi
RUNS, TRAIN_MS, OFF_S, PLAT_S, RUN_S, OVERHEAD = 30, 60000.0, 30.0, 30.0, 120.0, 1.15
SIGMA_CONV_UV, R_SH, I_ON_A = 10.0, 0.100, 4.984 / 10.0        # ASSUMPTION (1 LSB); host defaults --r-shunt, --v-load, --r-ohm
JITTER_US, DRAWS, SETS = 715.0, 120000, 4000
MIN_GAP, MAX_GAP = 1.0, 2000.0


def S_train(x, n, P, w):
    span = (n - 1) * P + w
    xc = np.clip(x, 0.0, span)
    q = np.minimum(np.floor(xc / P), n - 1)
    return q * w + np.minimum(xc - q * P, w)


def windows(n, P, w):
    nw = int(math.ceil(((n - 1) * P + w + 2 * TR + TC) / TR)) + 2
    return -TR - TC + np.arange(nw) * TR


def r_draws(rng, n, P, w, ndraw, chunk=8000, u_rel=0.0):
    """Model-2 draws, uniform comb phase. u_rel > 0: each draw has its own true comb scale s = 1 + u_rel Z
    (Tr s, Tc s), the estimator weight Tr/Tc = 2 is unchanged (P2 convention for u(Tr))."""
    st = windows(n, P, w)
    out = np.empty(ndraw)
    for i0 in range(0, ndraw, chunk):
        m = min(chunk, ndraw - i0)
        s = (1.0 + u_rel * rng.standard_normal(m)) if u_rel > 0 else np.ones(m)
        th = rng.uniform(0, 1, m) * TR * s
        u = st[None, :] * s[:, None] + th[:, None]
        out[i0:i0 + m] = (TR / TC) * np.sum(S_train(u + TC * s[:, None], n, P, w) - S_train(u, n, P, w), axis=1) / (n * w) - 1.0
    return out


def host_identity(rng, n, P, w, ndraw=300):
    """alpha_I_m3 on synthetic CNVR data (latency mid-range, so windows are recovered exactly) vs the vectorised r_n."""
    st = windows(n, P, w)
    d = 0.0
    for _ in range(ndraw):
        th = rng.uniform(0, TR)
        s = (st + th) * 1e3
        ov = S_train((st + th + TC), n, P, w) - S_train(st + th, n, P, w)
        I = 1.0 + 449.0 * ov / TC
        t_det = s + TC * 1e3 + TC * 1e3 + eh.CNVR_LATENCY_US / 2
        a = eh.alpha_I_m3(t_det, I, 1.0, 450.0, 0.0, ((n - 1) * P + w) * 1e3, n * w * 1e3, TR * 1e3, TC * 1e3, TC * 1e3)['alpha_I']
        r = (TR / TC) * np.sum(ov) / (n * w) - 1.0
        d = max(d, abs(a - r))
    return d


def noise_sd(n, P, w):
    """Linearised SD of alpha_I from conversion noise (relative units, Delta I = 1)."""
    sr = SIGMA_CONV_UV * 1e-6 / (R_SH * I_ON_A)
    nW = len(windows(n, P, w))
    n_off = int(OFF_S * 1000 / TR)
    n_pl = int((PLAT_S * 1000 - TC) / TR)
    g = TR / (n * w)
    v = sr ** 2 * (g ** 2 * nW + (1 - g * nW) ** 2 / n_off + 1.0 / n_pl)
    return math.sqrt(v), sr, nW, n_off, n_pl


def noisy_alpha(rng, r, sr, nW, n_off, n_pl, g):
    z = rng.standard_normal((4, r.size))
    num = (1 + r) + g * sr * (math.sqrt(nW) * z[0] - nW * z[1] / math.sqrt(n_off))
    den = 1 + sr * (z[2] / math.sqrt(n_pl) - z[1] / math.sqrt(n_off))
    return num / den - 1.0


def u_rel_rho(n, P):
    n_lab = (n * P + 4000.0) / TR
    u_tr = JITTER_US * math.sqrt(12.0 / n_lab ** 3) / (TR * 1e3)
    u_p = (1.0 / math.sqrt(6.0)) / max(n - 1, 1) / (P * 1e3)
    return math.sqrt(u_tr ** 2 + u_p ** 2), u_tr, u_p


def campaigns(rng, rpool, R, sets, sdp_tot, sr, nW, n_off, n_pl, g):
    """SD_obs / SD_pred for `sets` campaigns of R runs; rpool = draws with per-draw true comb (u(Tr) included)."""
    idx = rng.integers(0, rpool.size, (sets, R))
    a = noisy_alpha(rng, rpool[idx].ravel(), sr, nW, n_off, n_pl, g).reshape(sets, R)
    return a.std(axis=1, ddof=1) / sdp_tot


def chi_band(R):
    return math.sqrt(chi2.ppf(0.025, R - 1) / (R - 1)), math.sqrt(chi2.ppf(0.975, R - 1) / (R - 1))


def nudge_v3(w, P0):
    for frac in sorted(np.linspace(-0.03, 0.03, 601), key=abs):
        P = P0 * (1 + frac)
        gap_us = int(math.ceil((P - w) * 1e3 - 1e-6))
        P = (round(w * 1e3) + gap_us) / 1e3
        if not (MIN_GAP <= P - w <= MAX_GAP) or w / P > 0.25 + 1e-12:
            continue
        if rv.k_min_v3(w, P, TC, TR, N)['K'] >= KSTAR:
            return gap_us, P, frac
    return None


def evaluate(cell, seeds, rng_global=None):
    w = cell['w']
    P = cell['P']
    n = int(cell['n_lock']) if cell.get('n_lock') else max(1, int(round(TRAIN_MS / P)))
    D = w / P
    out = dict(n_pulses=n)
    out['sd_pred_M1'] = math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0.0)) / D
    out['sd_pred_M2'] = math.sqrt(max(s3b.RV_n_fourier(w, P, TC, TR, n, Q=200000), 0.0))
    out['sd_M2_exact'] = math.sqrt(max(tm.rvn(w, P, n, TC, TR), 0.0))
    u, u_tr, u_p = u_rel_rho(n, P)
    out.update(u_rel_rho=u, u_rel_Tr=u_tr, u_rel_P=u_p)
    pools, ppools, sds = [], [], []
    for s in seeds:
        rng = np.random.default_rng([s, int(w * 1000), int(P * 1000)])
        r = r_draws(rng, n, P, w, DRAWS)
        pools.append(r)
        sds.append(float(r.std(ddof=1)))
        ppools.append(r_draws(np.random.default_rng([s, 5, int(w * 1000), int(P * 1000)]), n, P, w, DRAWS, u_rel=u))
    rnom = np.concatenate(pools)
    out['sd_M2_mc'] = float(rnom.std(ddof=1))
    out['sd_M2_mc_seeds'] = sds
    ref = out['sd_pred_M2']
    out['mc_rel_diff'] = (out['sd_M2_mc'] / ref - 1) if ref > 1e-5 else float('nan')
    out['mc_abs_diff'] = out['sd_M2_mc'] - ref
    out['stop_cell'] = int((ref > 1e-5 and abs(out['mc_rel_diff']) > 0.01) or (ref <= 1e-5 and abs(out['mc_abs_diff']) > 1e-6))
    out['closed_vs_exact_rel'] = (out['sd_pred_M2'] / out['sd_M2_exact'] - 1) if out['sd_M2_exact'] > 1e-5 else out['sd_pred_M2'] - out['sd_M2_exact']
    out['m2_zero_nominal'] = int(out['sd_M2_exact'] < 1e-5)
    out['host_identity_maxabs'] = host_identity(np.random.default_rng([seeds[0], 7, int(P * 1000)]), n, P, w)
    sdn, sr, nW, n_off, n_pl = noise_sd(n, P, w)
    g = TR / (n * w)
    out.update(sd_noise=sdn, n_windows=nW)
    sdp_tot = math.sqrt(out['sd_M2_exact'] ** 2 + sdn ** 2)
    out['sd_pred_tot'] = sdp_tot
    ratios, per = [], []
    for s, pp in zip(seeds, ppools):
        rng = np.random.default_rng([s, 11, int(w * 1000), int(P * 1000)])
        rr = campaigns(rng, pp, RUNS, SETS, sdp_tot, sr, nW, n_off, n_pl, g)
        ratios.append(rr)
        per.append((float(np.quantile(rr, 0.025)), float(np.quantile(rr, 0.975))))
    allr = np.concatenate(ratios)
    lo, hi = float(np.quantile(allr, 0.025)), float(np.quantile(allr, 0.975))
    out.update(lo_accept=lo, hi_accept=hi, lo_seed_min=min(p[0] for p in per), hi_seed_max=max(p[1] for p in per))
    out['sd_true_pool'] = float(np.concatenate(ppools).std(ddof=1))
    # sensitivity of the band to u(Tr) x 10 and to u(Tr) = 0
    for tag, uu in (('u10', 10 * u), ('u0', 0.0)):
        p10 = r_draws(np.random.default_rng([seeds[0], 13, int(P * 1000)]), n, P, w, RUNS * 2000, u_rel=uu)
        rr10 = campaigns(np.random.default_rng([seeds[0], 14, int(P * 1000)]), p10, RUNS, 2000, sdp_tot, sr, nW, n_off, n_pl, g)
        out['lo_accept_' + tag] = float(np.quantile(rr10, 0.025))
        out['hi_accept_' + tag] = float(np.quantile(rr10, 0.975))
    rpool = np.concatenate(ppools)
    # naive rules
    s1 = math.sqrt(tm.sigma1_sq(w, P, TC))
    Nw = n * P / TR
    out['sd_iid'] = s1 / (D * math.sqrt(Nw))
    out['R_bound1'] = tm.worst_rel_train(w, TC, TR)
    out['sd_rect'] = out['R_bound1'] / math.sqrt(3)
    cl, ch = chi_band(RUNS)
    A = (lo * sdp_tot, hi * sdp_tot)
    for key in ('iid', 'rect'):
        sh = math.sqrt(out['sd_' + key] ** 2 + sdn ** 2)
        B = (cl * sh, ch * sh)
        out['disc_' + key] = int(A[1] < B[0] or B[1] < A[0])
    out['discriminating'] = int(out['disc_iid'] and out['disc_rect'])
    # sensitivity for P2
    e = 1e-4
    out['dsdM2_dlnTc'] = (math.sqrt(max(tm.rvn(w, P, n, TC * (1 + e), TR * (1 + e)), 0.0)) - out['sd_M2_exact']) / e
    km = rv.k_min_v3(w, P, TC, TR, N)
    out.update(K_min_v3=km['K'], res_a_v3=km['a'], res_b_v3=km['b'], b_stop=km['b_stop'])
    out['_pool'] = rpool
    out['_cfg'] = (u, sdn ** 2, sr, nW, n_off, n_pl, g)
    return out


def runs_needed(c, seeds, Rs=(40, 60, 90, 120, 180, 240)):
    u, sdn2, sr, nW, n_off, n_pl, g = c['_cfg']
    sdp = c['sd_pred_tot']
    for R in Rs:
        rr = campaigns(np.random.default_rng([seeds[0], 17, R]), c['_pool'], R, 2000, sdp, sr, nW, n_off, n_pl, g)
        A = (float(np.quantile(rr, 0.025)) * sdp, float(np.quantile(rr, 0.975)) * sdp)
        cl, ch = chi_band(R)
        ok = True
        for key in ('iid', 'rect'):
            sh = math.sqrt(c['sd_' + key] ** 2 + sdn2)
            if not (A[1] < cl * sh or ch * sh < A[0]):
                ok = False
        if ok:
            return R
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--n-seeds', type=int, default=3)
    ap.add_argument('--global-sets', type=int, default=2000)
    ap.add_argument('--sigma-conv-uv', type=float, default=SIGMA_CONV_UV, help='per-window shunt noise (P2: measured off-phase SD)')
    ap.add_argument('--jitter-us', type=float, default=JITTER_US, help='CNVR timestamp jitter rms (P2: measured)')
    ap.add_argument('--tr-ms', type=float, default=TR)
    ap.add_argument('--i-on-a', type=float, default=I_ON_A)
    ap.add_argument('--off-s', type=float, default=OFF_S)
    ap.add_argument('--plat-s', type=float, default=PLAT_S)
    ap.add_argument('--out-dir', default='P2')
    ap.add_argument('--tag', default='FINAL')
    a = ap.parse_args()
    if a.n_seeds < 3:
        sys.exit('at least 3 seeds')
    globals()['SIGMA_CONV_UV'] = a.sigma_conv_uv
    globals()['JITTER_US'] = a.jitter_us
    scale = a.tr_ms / TR
    globals()['TR'] = a.tr_ms; globals()['TC'] = a.tr_ms / 2.0
    globals()['I_ON_A'] = a.i_on_a; globals()['OFF_S'] = a.off_s; globals()['PLAT_S'] = a.plat_s
    globals()['RUN_S'] = a.off_s + a.plat_s + TRAIN_MS / 1000.0
    OUT = ROOT / a.out_dir; OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    seeds = [a.seed + i for i in range(a.n_seeds)]
    v2 = [r for r in csv.DictReader(open(ROOT / 'P1' / 'E1_GRID_v2.csv', encoding='utf-8')) if r['feasible'] == '1']
    role_map = {'null (a even)': 'aeven (M1 zero; M2 zero iff nP/Tr integer)'}
    cells = []
    for r in v2:
        w = round(float(r['w_ms']) * scale * 1e3) / 1e3
        gap_us = int(round(int(r['gap_us']) * scale))
        gap_us = max(gap_us, 3 * int(round(w * 1e3)) + 1)   # firmware duty <= 25 % after rounding (P2A 04-12)
        P = (round(w * 1e3) + gap_us) / 1e3
        role = role_map.get(r['role'], r['role'])
        nudged = 0
        if r['role'] == 'main' and rv.k_min_v3(w, P, TC, TR, N)['K'] < KSTAR:
            nn = nudge_v3(w, float(r['P_ms']) * scale)
            if nn is not None:
                gap_us, P, _ = nn
                nudged = 1
        m1zero = int(r['sd_pred'] != '' and float(r['sd_pred']) < 1e-4)
        cells.append(dict(point_id=r['point_id'], role=role, w=w, P=P, gap_us=gap_us, v2_P=float(r['P_ms']), v2_sd_pred=float(r['sd_pred']),
                          target_K=r['target_K'], nudged_v3=nudged, m1_zero_v2=m1zero))
    # CP1d 1+3: a-even cells locked to train = 441 Tr (n0 = round(441 Tr / P)); add one odd-n pair cell (n0 + 1) each
    pairs = []
    for c in cells:
        if c['role'].startswith('aeven'):
            n0 = int(round(N * TR / c['P']))
            c['n_lock'] = n0
            p = dict(c); p['point_id'] = c['point_id'] + '_pair_n%d' % (n0 + 1); p['role'] = 'pair_nodd (M2 nonzero; M1 zero)'; p['n_lock'] = n0 + 1
            pairs.append(p)
    cells.extend(pairs)
    rows = []
    for c in cells:
        ev = evaluate(c, seeds)
        c.update(ev)
        print('%-24s n=%4d M1 %.6f M2 %.6f exact %.6f mc %.6f (%+.3f%%) stop %d noise %.6f band [%.3f; %.3f] iid %.4f rect %.4f disc %d/%d K %.2f host %.1e' % (
            c['point_id'], c['n_pulses'], c['sd_pred_M1'], c['sd_pred_M2'], c['sd_M2_exact'], c['sd_M2_mc'], 100 * (c['mc_rel_diff'] if c['mc_rel_diff'] == c['mc_rel_diff'] else 0),
            c['stop_cell'], c['sd_noise'], c['lo_accept'], c['hi_accept'], c['sd_iid'], c['sd_rect'], c['disc_iid'], c['disc_rect'], c['K_min_v3'], c['host_identity_maxabs']), flush=True)
    ok_cells = [c for c in cells if not c['stop_cell']]
    # global rule
    cnt = np.zeros(a.global_sets, dtype=int)
    for c in ok_cells:
        u, sdn2, sr, nW, n_off, n_pl, g = c['_cfg']
        rng = np.random.default_rng([a.seed + 100, int(c['w'] * 1000), int(c['P'] * 1000)])
        fresh = r_draws(rng, c['n_pulses'], c['P'], c['w'], RUNS * a.global_sets, u_rel=u)
        rr = campaigns(np.random.default_rng([a.seed + 101, int(c['P'] * 1000)]), fresh, RUNS, a.global_sets, c['sd_pred_tot'], sr, nW, n_off, n_pl, g)
        cnt += ((rr < c['lo_accept']) | (rr > c['hi_accept'])).astype(int)
        c['p_out_fresh'] = float(np.mean((rr < c['lo_accept']) | (rr > c['hi_accept'])))
    k = 0
    while np.mean(cnt > k) > 0.02:
        k += 1
    from scipy.stats import binom
    kb = 0
    while binom.sf(kb, len(ok_cells), 0.05) > 0.02:
        kb += 1
    n_disc = sum(c['discriminating'] for c in ok_cells)
    proposal = None
    if n_disc < 24:
        need = []
        for c in ok_cells:
            if not c['discriminating']:
                R = runs_needed(c, seeds)
                need.append(dict(cell=c['point_id'], runs=R))
        reach = [x for x in need if x['runs'] is not None]
        reach.sort(key=lambda x: x['runs'])
        add_h, chosen = 0.0, []
        for x in reach:
            if n_disc + len(chosen) >= 24:
                break
            chosen.append(x)
            add_h += (x['runs'] - RUNS) * RUN_S * OVERHEAD / 3600
        proposal = dict(per_cell=need, cheapest_to_24=chosen, extra_hours_runs=add_h, reached_24=bool(n_disc + len(chosen) >= 24))
    # outputs
    keys = ['point_id', 'role', 'w_ms', 'x_w_over_Tc', 'D_actual_pct', 'gap_us', 'P_ms', 'rho', 'n_pulses', 'target_K', 'K_min_v3', 'res_a_v3', 'res_b_v3',
            'b_stop', 'nudged_v3', 'runs', 'm1_zero_v2', 'm2_zero_nominal', 'sd_pred_M1', 'sd_pred_M2', 'sd_M2_exact', 'sd_M2_mc', 'mc_rel_diff', 'stop_cell',
            'sd_noise', 'sd_pred_tot', 'sd_true_pool', 'u_rel_rho', 'lo_accept', 'hi_accept', 'lo_seed_min', 'hi_seed_max', 'lo_accept_u10', 'hi_accept_u10',
            'lo_accept_u0', 'hi_accept_u0',
            'sd_iid', 'sd_rect', 'R_bound1', 'disc_iid', 'disc_rect', 'discriminating', 'dsdM2_dlnTc', 'p_out_fresh', 'host_identity_maxabs']
    with open(OUT / ('E1_GRID_%s.csv' % a.tag), 'w', newline='', encoding='utf-8') as f:
        wr = csv.DictWriter(f, keys)
        wr.writeheader()
        for c in cells:
            row = dict(c, w_ms=round(c['w'], 3), x_w_over_Tc=round(c['w'] / TC, 4), D_actual_pct=round(100 * c['w'] / c['P'], 4), P_ms=round(c['P'], 4),
                       rho=round(TR / c['P'], 7), runs=RUNS)
            for kk in keys:
                v = row.get(kk)
                if isinstance(v, float):
                    row[kk] = ('%.6g' % v) if kk not in ('P_ms', 'rho', 'w_ms') else v
            wr.writerow({kk: row.get(kk, '') for kk in keys})
    roles = {}
    for c in ok_cells:
        roles[c['role']] = roles.get(c['role'], 0) + 1
    hours = len(ok_cells) * RUNS * RUN_S * OVERHEAD / 3600
    big = max(ok_cells, key=lambda c: abs(c['sd_pred_M2'] / c['sd_pred_M1'] - 1) if c['sd_pred_M1'] > 1e-4 else -1)
    summ = dict(tr_ms=TR, tc_ms=TC, i_on_a=I_ON_A, off_s=OFF_S, plat_s=PLAT_S, sigma_conv_uv=SIGMA_CONV_UV, jitter_us=JITTER_US, scale=scale, seeds=seeds, draws_per_seed=DRAWS, sets_per_seed=SETS, global_sets=a.global_sets, runs=RUNS, n_cells=len(cells), n_ok=len(ok_cells),
                stopped=[c['point_id'] for c in cells if c['stop_cell']], nudged=[c['point_id'] for c in cells if c['nudged_v3']], roles=roles,
                n_disc=n_disc, n_disc_iid=sum(c['disc_iid'] for c in ok_cells), n_disc_rect=sum(c['disc_rect'] for c in ok_cells),
                k_allowed=k, p_false_fail=float(np.mean(cnt > k)), p_false_fail_k_minus_1=float(np.mean(cnt > k - 1)) if k > 0 else None,
                count_mean=float(cnt.mean()), k_binomial=kb, p_binomial=float(binom.sf(kb, len(ok_cells), 0.05)),
                machine_hours=hours, nights_8h=math.ceil(hours / 8), run_s=RUN_S * OVERHEAD,
                max_mc_rel_diff=max(abs(c['mc_rel_diff']) for c in ok_cells if c['mc_rel_diff'] == c['mc_rel_diff']),
                max_closed_vs_exact=max(abs(c['closed_vs_exact_rel']) for c in ok_cells), max_host_identity=max(c['host_identity_maxabs'] for c in cells),
                m1_zero_cells=[dict(cell=c['point_id'], sd_M2=c['sd_pred_M2']) for c in cells if c['m1_zero_v2']],
                m2_zero_cells=[dict(cell=c['point_id'], sd_M1=c['sd_pred_M1'], sd_noise=c['sd_noise']) for c in cells if c['m2_zero_nominal']],
                largest_M1_to_M2=dict(cell=big['point_id'], M1=big['sd_pred_M1'], M2=big['sd_pred_M2'], rel=big['sd_pred_M2'] / big['sd_pred_M1'] - 1),
                band_lo_min=min(c['lo_accept'] for c in ok_cells), band_hi_max=max(c['hi_accept'] for c in ok_cells),
                u_rel_rho_max=max(c['u_rel_rho'] for c in ok_cells), sd_noise_range=[min(c['sd_noise'] for c in ok_cells), max(c['sd_noise'] for c in ok_cells)],
                band_shift_u10_max=max(max(abs(c['lo_accept_u10'] - c['lo_accept']), abs(c['hi_accept_u10'] - c['hi_accept'])) for c in ok_cells),
                fragile_u10=[dict(cell=c['point_id'], lo=c['lo_accept'], hi=c['hi_accept'], lo_u10=c['lo_accept_u10'], hi_u10=c['hi_accept_u10'],
                                  lo_u0=c['lo_accept_u0'], hi_u0=c['hi_accept_u0'])
                             for c in ok_cells if max(abs(c['lo_accept_u10'] - c['lo_accept']), abs(c['hi_accept_u10'] - c['hi_accept'])) > 0.05],
                band_shift_u0_max=max(max(abs(c['lo_accept_u0'] - c['lo_accept']), abs(c['hi_accept_u0'] - c['hi_accept'])) for c in ok_cells),
                p_out_fresh_range=[min(c['p_out_fresh'] for c in ok_cells), max(c['p_out_fresh'] for c in ok_cells)],
                proposal=proposal, assumptions=dict(sigma_conv_uV=SIGMA_CONV_UV, R_sh=R_SH, I_on_A=I_ON_A, cnvr_jitter_us=JITTER_US,
                                                     note='sigma_conv and jitter are assumptions; P2 recomputes the bands with measured values'),
                runtime_s=round(time.time() - t0, 1))
    (OUT / ('e1_grid_%s_summary.json' % a.tag.lower())).write_text(json.dumps(summ, indent=1, default=float), encoding='utf-8')
    print(json.dumps({kk: v for kk, v in summ.items() if kk not in ('proposal',)}, indent=1, default=float))
    print('proposal', json.dumps(proposal, indent=1, default=float))


if __name__ == '__main__':
    main()
