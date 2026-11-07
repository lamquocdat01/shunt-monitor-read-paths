#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""t1b_v2.py -- Topic 22 / P1b. New numbers for THEORY_22_v2 (fixes C2, M1, M4, M6, M7, M8 of P1/PROOF_CHECK_22.md).

Decision rule (same as P1, minus the literal "every cell <= 2 SE"):
  R3  deterministic: closed form vs dense phase quadrature, rel <= 1e-3 or abs <= 1e-11.
  R2  Monte Carlo, >= 5 seeds pooled; any cell with |z| > 2 is re-run with new seeds (base + 1000) and 25 x draws;
      FAIL if |z| > 3 on the re-run.
MC never uses a variance formula: window averages come from the cumulative pulse function S(t).

Usage:  python code/t1b_v2.py --seed 22 --n-seeds 5
Writes: P1/t1b_v2_results.json, P1/t1b_v2_kcurve.csv, P1/fig_kcurve.png, P1/fig_design_chart.png
"""
import argparse
import csv
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'P1'
TC, TR, N = 68.10, 136.20, 441
CELLS = [dict(name='x0.5_D25', x=0.5, D=0.25, a=1, b=1), dict(name='x1_D25', x=1.0, D=0.25, a=1, b=2),
         dict(name='x0.2_D10', x=0.2, D=0.10, a=1, b=1), dict(name='x1.5_D25', x=1.5, D=0.25, a=1, b=3)]
K_TABLE = [0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0]


def S(t, w, P):
    q = np.floor(t / P)
    return q * w + np.minimum(t - q * P, w)


def c2(m, D):
    return (np.sin(np.pi * m * D) / (np.pi * m)) ** 2


# ------------------------------------------------------------------ C2: K curve ----
def p_of_k(cell, K):
    """Beat count K of harmonic b over N windows: b*rho = a - K/N (P grows, duty falls)."""
    P0 = TR * cell['b'] / cell['a']
    w = cell['D'] * P0
    rho = (cell['a'] - K / N) / cell['b']
    return w, TR / rho


def kcurve_exact(cell, K):
    w, P = p_of_k(cell, K)
    return math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0.0)) / (w / P)


def kcurve_fejer(cell, K, jmax=400):
    """Resonant harmonics m = j b with Fejer factor sinc^2(jK); the rest at their 1/N average."""
    w, P = p_of_k(cell, K)
    D, tau = w / P, TC / P
    j = np.arange(1, jmax + 1, dtype=float)
    m = j * cell['b']
    res_w = 2 * c2(m, D) * np.sinc(m * tau) ** 2
    v_res = float(np.sum(res_w * np.sinc(j * K) ** 2))
    v_env = float(np.sum(res_w * np.minimum(1.0, 1.0 / (np.pi * j * max(K, 1e-12)) ** 2)))
    s1 = tm.sigma1_sq(w, P, TC)
    v_nr = max(s1 - float(np.sum(res_w)), 0.0) / N
    return math.sqrt(v_res + v_nr) / D, math.sqrt(v_env + v_nr) / D


def eps_mc(rng, w, P, M, chunk=2000):
    k = np.arange(N) * TR
    out = []
    for i in range(0, M, chunk):
        t = rng.random(min(chunk, M - i))[:, None] * P + k
        out.append(((S(t + TC, w, P) - S(t, w, P)) / TC).mean(axis=1) - w / P)
    return np.concatenate(out)


def var_se(x):
    d = x - x.mean()
    v = float((d ** 2).mean())
    return v * len(x) / (len(x) - 1), math.sqrt(max(float((d ** 4).mean()) - v ** 2, 0.0) / len(x))


# ------------------------------------------------------------------ M1: unlock rule ---
def k_min_v2(w, P, bmax=8, wmin=0.25):
    """[P1b definition, renamed from k_min in P1c; body unchanged. Superseded by resonance_v3.k_min_v3 (R-M1 of
    P1/PROOF_CHECK_22_R.md: b <= max(8, 4/rho) misses resonances b = 9..18 at x = 0.2). Kept so that the v2 outputs
    stay reproducible; `k_min` below is an alias to this function.]
    Smallest beat count over resonances a/b whose resonant weight W_b is >= wmin * sigma1^2 / N, i.e. a resonance that,
    if locked, would add at least a quarter of the unlocked variance level. (A threshold relative to sigma1^2 itself,
    1 %, missed rho = 1/15 at x = 3, D = 0.10, where W_15 = 0.47 % of sigma1^2 still dominates; found in P1b.)
    b runs to max(bmax, 4/rho): when P >> Tr the strong resonances are rho = 1/b with b ~ P/Tr (pulse-locked),
    which a fixed b <= 8 misses (found in P1b on the cell x = 3, D = 0.10, rho = 1/15)."""
    D, tau, rho = w / P, TC / P, TR / P
    s1 = tm.sigma1_sq(w, P, TC)
    best, arg = float('inf'), None
    for b in range(1, max(bmax, int(math.ceil(4 / rho))) + 1):
        j = np.arange(1, 200, dtype=float)
        W = float(np.sum(2 * c2(j * b, D) * np.sinc(j * b * tau) ** 2))
        if s1 <= 0 or W < wmin * s1 / N:
            continue
        a = round(b * rho)
        if a < 1:
            continue
        K = N * abs(b * rho - a)
        if K < best:
            best, arg = K, (a, b)
    return best, arg


k_min = k_min_v2   # P1c: alias keeps make_e1_grid_v2.py / v2 numbers reproducible; new definition = resonance_v3.k_min_v3


# ------------------------------------------------------------------ M7: exact MWIN ----
def G_train(t, w, P, n):
    """int_0^t S_train, S_train = sum_j clip(u - jP, 0, w)."""
    t = np.asarray(t, dtype=float)[..., None]
    u = t - np.arange(n) * P
    g = np.where(u <= 0, 0.0, np.where(u < w, u ** 2 / 2, w ** 2 / 2 + w * (u - w)))
    return g.sum(axis=-1)


def mwin_exact(w, P, n):
    Sp = (n - 1) * P + w
    L = Sp - TC
    K0 = int(math.floor(L / TR))
    r0 = L - K0 * TR
    if K0 < 1:
        return float('nan'), K0

    def I(a, b):  # int_a^b Y(t) dt
        return float((G_train(b + TC, w, P, n) - G_train(a + TC, w, P, n) - G_train(b, w, P, n) + G_train(a, w, P, n)) / TC)
    part1 = sum(I(k * TR, k * TR + r0) for k in range(K0 + 1)) / (K0 + 1)
    part2 = sum(I(k * TR + r0, (k + 1) * TR) for k in range(K0)) / K0
    mean = (part1 + part2) / TR
    return mean / (n * w / Sp) - 1, K0


def mwin_mc(rng, w, P, n, M):
    Sp = (n - 1) * P + w
    th = rng.random(M) * TR
    K = np.floor((Sp - TC - th) / TR).astype(int) + 1
    Kmax = int(K.max())
    k = np.arange(Kmax) * TR
    out = np.empty(M)
    for i0 in range(0, M, 4000):
        i1 = min(i0 + 4000, M)
        t = th[i0:i1, None] + k
        Sa = S(np.clip(t, 0, Sp), w, P)
        Sb = S(np.clip(t + TC, 0, Sp), w, P)
        y = (Sb - Sa) / TC
        mask = np.arange(Kmax)[None, :] < K[i0:i1, None]
        out[i0:i1] = (y * mask).sum(axis=1) / K[i0:i1]
    return out / (n * w / Sp) - 1


# ------------------------------------------------------------------ M8: host polling --
def polled_var(w, P, Th, jitter, rng, n_reads=200, reps=64):
    """Host reads every Th (+ Gaussian jitter) the latest COMPLETED shunt window (windows every TR, length TC).
    Exact variance over the load phase for each jitter realisation, via the lag sum with real start times."""
    vs = []
    for _ in range(reps):
        tr = np.arange(n_reads) * Th + jitter * rng.standard_normal(n_reads) + 5 * TR
        idx = np.floor((tr - TC) / TR).astype(int)          # last window [k TR, k TR + TC) completed before tr
        starts = idx * TR
        d = starts[:, None] - starts[None, :]
        vs.append(float(tm.cov_f(d.ravel(), w, P, TC).mean()))
    ideal = np.arange(n_reads) * Th
    d = ideal[:, None] - ideal[None, :]
    return float(np.mean(vs)), float(np.std(vs)), float(tm.cov_f(d.ravel(), w, P, TC).mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--n-seeds', type=int, default=5)
    ap.add_argument('--draws', type=int, default=20000)
    args = ap.parse_args()
    if args.n_seeds < 5:
        sys.exit('at least 5 seeds')
    seeds = [args.seed + i for i in range(args.n_seeds)]
    seeds2 = [args.seed + 1000 + i for i in range(args.n_seeds)]
    t0 = time.time()
    res = dict(config=dict(Tc_ms=TC, Tr_ms=TR, N=N, seeds=seeds, seeds_recheck=seeds2, draws=args.draws))

    # ---- C2: K curves, exact + Fejer + envelope, R3 + R2
    rows, kc = [], []
    grid_K = np.round(np.arange(0, 10.001, 0.02), 4)
    for c in CELLS:
        for K in grid_K:
            ex = kcurve_exact(c, K)
            fe, env = kcurve_fejer(c, K)
            kc.append(dict(cell=c['name'], K=float(K), sd_exact=ex, sd_fejer=fe, sd_env=env))
        for K in K_TABLE:
            w, P = p_of_k(c, K)
            D = w / P
            an = tm.var_m1(w, P, TC, TR, N)
            th = (np.arange(40000) + 0.5) / 40000 * P
            k = np.arange(N) * TR
            q = np.empty(len(th))
            for i0 in range(0, len(th), 2000):
                t = th[i0:i0 + 2000, None] + k
                q[i0:i0 + 2000] = ((S(t + TC, w, P) - S(t, w, P)) / TC).mean(axis=1) - D
            v_quad = float((q ** 2).mean())
            samples = [eps_mc(np.random.default_rng([s, int(K * 1000), c['b'], int(c['x'] * 100)]), w, P, args.draws // 2) for s in seeds]
            x = np.concatenate(samples)
            v, se = var_se(x)
            z = (v - an) / se if se > 0 and abs(v - an) > 1e-13 else 0.0
            z2 = None
            if abs(z) > 2:
                x2 = np.concatenate([eps_mc(np.random.default_rng([s, int(K * 1000), c['b'], int(c['x'] * 100), 7]), w, P, 25 * (args.draws // 2)) for s in seeds2])
                v2, se2 = var_se(x2)
                z2 = (v2 - an) / se2 if se2 > 0 and abs(v2 - an) > 1e-13 else 0.0
            fe, env = kcurve_fejer(c, K)
            rows.append(dict(cell=c['name'], K=K, P_change_pct=100 * (P / (TR * c['b'] / c['a']) - 1), D_actual=D, sd_exact=math.sqrt(max(an, 0)) / D,
                             sd_quad=math.sqrt(v_quad) / D, sd_mc=math.sqrt(v) / D, z=z, z_recheck=z2, sd_fejer=fe, sd_env=env,
                             sd_iid_rule=tm.sigma1_sq(w, P, TC) ** 0.5 / D / math.sqrt(N),
                             r3_ok=abs(v_quad - an) <= max(1e-3 * max(v_quad, an), 1e-11),
                             seed_min=min(math.sqrt(var_se(s_)[0]) / D for s_ in samples), seed_max=max(math.sqrt(var_se(s_)[0]) / D for s_ in samples)))
        print('kcurve', c['name'], round(time.time() - t0), flush=True)
    res['kcurve_table'] = rows
    res['kcurve_r3_pass'] = all(r['r3_ok'] for r in rows)
    res['kcurve_r2_fail'] = sum(1 for r in rows if r['z_recheck'] is not None and abs(r['z_recheck']) > 3)
    res['kcurve_r2_rechecked'] = sum(1 for r in rows if r['z_recheck'] is not None)
    fe_err = [abs(k['sd_fejer'] - k['sd_exact']) for k in kc]
    res['fejer_max_abs_err'] = max(fe_err)
    res['env_holds'] = all(k['sd_env'] >= k['sd_exact'] - 1e-6 for k in kc if k['K'] >= 0.5)
    res['env_violations'] = [k for k in kc if k['K'] >= 0.5 and k['sd_env'] < k['sd_exact'] - 1e-6][:5]
    with open(OUT / 't1b_v2_kcurve.csv', 'w', newline='', encoding='utf-8') as f:
        wr = csv.DictWriter(f, list(kc[0].keys()))
        wr.writeheader()
        wr.writerows(kc)

    # ---- M1: unlock rule. Sample P around each nominal grid point
    rng = np.random.default_rng([seeds[0], 99])
    xs = [0.2, 0.35, 0.5, 0.7, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]
    worst_ratio_unlocked, worst_ratio_locked, n_unl, n_lock = 0.0, 0.0, 0, 0
    under = []
    for D in (0.05, 0.10, 0.25):
        for x in xs:
            w = x * TC
            for dlt in rng.uniform(-0.05, 0.05, 300):
                P = w / D * (1 + dlt)
                Dp = w / P
                sd = math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0.0)) / Dp
                iid = math.sqrt(tm.sigma1_sq(w, P, TC)) / Dp / math.sqrt(N)
                if iid <= 1e-12:
                    continue
                Km, ab = k_min(w, P)
                ratio = sd / iid
                if Km >= math.sqrt(N) / math.pi:
                    worst_ratio_unlocked = max(worst_ratio_unlocked, ratio)
                    n_unl += 1
                else:
                    worst_ratio_locked = max(worst_ratio_locked, ratio)
                    n_lock += 1
                    under.append((Km, ratio))
    res['unlock_rule'] = dict(K_threshold=math.sqrt(N) / math.pi, n_unlocked=n_unl, n_locked=n_lock,
                              c_N_max_ratio_unlocked=worst_ratio_unlocked, max_ratio_locked=worst_ratio_locked,
                              ratio_by_K=[dict(K_lo=lo, K_hi=hi, max_ratio=max([r for k, r in under if lo <= k < hi] or [0.0]))
                                          for lo, hi in ((0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 6.7))])
    print('unlock', round(time.time() - t0), flush=True)

    # ---- M6: rectangular assumption, both directions
    rmin, rmax, arg_min = 10.0, 0.0, None
    for Lr in np.geomspace(1e-4, 0.5, 400):
        for Hr in np.linspace(Lr, 0.5, 200):
            r = math.sqrt(3) * math.sqrt(max(Hr - Lr / 3 - Hr ** 2, 0.0)) / (1 - Hr)
            if r < rmin:
                rmin, arg_min = r, (Lr, Hr)
            rmax = max(rmax, r)
    lim = [dict(L=L_, r_min_closed=math.sqrt(3) * math.sqrt(2 * L_ / 3 - L_ ** 2) / (1 - L_)) for L_ in (0.001, 0.01, 0.0033, 0.05, 0.1)]
    res['rect'] = dict(r_min=rmin, r_max=rmax, arg_min=arg_min, limits=lim)

    # ---- M7: Proposition E, exact vs approximation vs MC
    cases = [(100.0, 0.5, 10), (68.1, 0.05, 44), (204.3, 0.25, 73), (30.0, 0.25, 500), (68.1, 0.25, 20), (68.1, 0.25, 60), (68.1, 0.25, 150),
             (34.05, 0.10, 30), (102.15, 0.05, 29), (13.62, 0.10, 100), (300.0, 0.25, 50)]
    mw = []
    for w, D, n in cases:
        P = w / D
        ex, K0 = mwin_exact(w, P, n)
        apx = tm.edge_alpha(w, P, n, TC)
        xs_ = np.concatenate([mwin_mc(np.random.default_rng([s, int(w * 10), n]), w, P, n, args.draws * 2) for s in seeds])
        m, se = float(xs_.mean()), float(xs_.std(ddof=1) / math.sqrt(len(xs_)))
        mw.append(dict(w=w, D=D, n=n, K0=K0, exact=ex, approx=apx, mc=m, se=se, z_exact=(m - ex) / se, z_approx=(m - apx) / se,
                       rel_err_approx=abs(apx - ex) / abs(ex) if ex else None))
    res['mwin'] = mw
    small = [r for r in mw if r['rel_err_approx'] is not None and r['rel_err_approx'] > 0.01]
    res['mwin_domain_K'] = max([r['K0'] for r in small] or [0]) + 1
    res['mwin_exact_max_abs_z'] = max(abs(r['z_exact']) for r in mw)
    print('mwin', round(time.time() - t0), flush=True)

    # ---- M8: sensitivity to Tc (Tr = 2 Tc) on the v1 grid points + host-polled model
    sens = []
    for D in (0.05, 0.10, 0.25):
        for x in xs:
            w = x * TC
            P = w / D
            if D < 1 and (P - w) > 2000:
                continue
            base = math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0.0)) / D
            e = 1e-4
            up = math.sqrt(max(tm.var_m1(w, P, TC * (1 + e), TR * (1 + e), N), 0.0)) / D
            sd10 = math.sqrt(max(tm.var_m1(w, P, TC * 1.10, TR * 1.10, N), 0.0)) / D
            Km, ab = k_min(w, P)
            sens.append(dict(x=x, D=D, sd=base, dsd_dlnTc=(up - base) / e, sd_at_Tc_plus10pct=sd10, K_min=Km, ab=ab))
    res['tc_sensitivity'] = sens
    rng2 = np.random.default_rng([seeds[0], 55])
    poll = []
    for (w, P) in [(36.0, 72.0), (18.0, 72.0), (54.0, 72.0)]:
        m_, s_, ideal = polled_var(w, P, 155.1, 1.0, rng2)
        poll.append(dict(w=w, P=P, Th=155.1, jitter_ms=1.0, sd_polled=math.sqrt(m_) / (w / P), sd_spread=s_, sd_ideal_A4=math.sqrt(max(ideal, 0)) / (w / P)))
    res['host_polled'] = poll
    print('m8', round(time.time() - t0), flush=True)

    # ---- JCGM 101: distribution of eps (marginal relative error) is not Gaussian
    dist = []
    for c in CELLS:
        for K in (0.0, 0.5, 7.0):
            w, P = p_of_k(c, K)
            D = w / P
            x = np.concatenate([eps_mc(np.random.default_rng([s, 3, int(K * 10), c['b']]), w, P, args.draws // 2) for s in seeds]) / D
            u = float(x.std())
            srt = np.sort(x)
            nin = int(math.ceil(0.95 * len(srt)))
            widths = srt[nin - 1:] - srt[:len(srt) - nin + 1]
            i = int(np.argmin(widths))
            dist.append(dict(cell=c['name'], K=K, u=u, cover_2u=float(np.mean(np.abs(x) <= 2 * u)), shortest95_half_over_u=float(widths[i] / 2 / u) if u else None,
                             lo=float(srt[i]), hi=float(srt[i + nin - 1])))
    res['distribution'] = dist

    # ---- M4: separate M1 / M3 tables for the 60 s train
    t_m1, t_m3 = [], []
    for x, D in [(0.5, 0.25), (1.0, 0.25), (1.0, 0.10), (1.0, 0.05), (0.2, 0.10), (1.5, 0.25), (2.0, 0.25), (3.0, 0.25), (0.05, 0.25)]:
        w, P = x * TC, x * TC / D
        n = max(1, int(round(60000 / P)))
        t_m1.append(dict(x=x, D=D, rho=TR / P, sigma1_rel=tm.sigma1_xD(x, D) / D, sd_N=math.sqrt(max(tm.var_m1(w, P, TC, TR, N), 0)) / D,
                         worst1_rel=tm.worst_single(w, P, TC) / D, note_mod=(N % round(1 / (TR / P)) if TR / P < 1 and abs(1 / (TR / P) - round(1 / (TR / P))) < 1e-9 else None)))
        t_m3.append(dict(x=x, D=D, n=n, sd_n=math.sqrt(max(tm.rvn(w, P, n, TC, TR), 0)), sd_1=math.sqrt(tm.rv1(w, TC, TR)), R=tm.worst_rel_train(w, TC, TR)))
    res['table_M1'] = t_m1
    res['table_M3'] = t_m3

    # ---- design rule chart numbers
    res['design'] = dict(R_at=[dict(x=x, R=tm.worst_rel_train(x * TC, TC, TR)) for x in (0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 10, 20)],
                         w_for_eps={('%g' % e): TC / e for e in (0.05, 0.02, 0.01)})
    res['runtime_s'] = round(time.time() - t0, 1)
    (OUT / 't1b_v2_results.json').write_text(json.dumps(res, indent=1, default=float), encoding='utf-8')

    # ---- figures
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
        for c, col in zip(CELLS, ['#1f77b4', '#d62728', '#2ca02c', '#9467bd']):
            ks = [k for k in kc if k['cell'] == c['name']]
            axs[0].plot([k['K'] for k in ks], [k['sd_exact'] for k in ks], color=col, lw=1.2, label='%s exact' % c['name'])
            axs[0].plot([k['K'] for k in ks], [k['sd_env'] for k in ks], color=col, lw=0.8, ls='--')
            tr_ = [r for r in rows if r['cell'] == c['name']]
            axs[0].plot([r['K'] for r in tr_], [r['sd_mc'] for r in tr_], 'o', ms=3, color=col)
        axs[0].set_yscale('log'); axs[0].set_ylim(1e-4, 2)
        axs[0].set_xlabel('beats K over the train (N = 441 windows)'); axs[0].set_ylabel('SD of relative error of marginal energy')
        axs[0].set_title('Predicted SD vs measured K (dashed: Fejer envelope; dots: MC)', fontsize=9)
        axs[0].legend(fontsize=7); axs[0].grid(alpha=.3, which='both')
        xg = np.linspace(0.05, 6, 600)
        axs[1].plot(xg, [tm.worst_rel_train(x * TC, TC, TR) for x in xg], label='worst case R(x), any train, any phase')
        axs[1].plot(xg, [math.sqrt(tm.rv1(x * TC, TC, TR)) for x in xg], label='SD for one pulse, uniform phase')
        axs[1].plot(xg, np.minimum(1, 1 / xg), 'k:', lw=0.8, label='min(1, 1/x)')
        axs[1].set_xlabel('x = w / T_c  (T_r = 2 T_c)'); axs[1].set_ylabel('relative error of marginal energy')
        axs[1].set_title('Design chart', fontsize=9); axs[1].legend(fontsize=7); axs[1].grid(alpha=.3)
        fig.tight_layout(); fig.savefig(OUT / 'fig_kcurve_design.png', dpi=200); plt.close(fig)
    except Exception as exc:  # noqa: BLE001
        print('figure skipped', exc)
    print('done', res['runtime_s'], 'R3', res['kcurve_r3_pass'], 'R2 fail', res['kcurve_r2_fail'], '/', res['kcurve_r2_rechecked'],
          'unlock c_N', round(worst_ratio_unlocked, 3), 'mwin domain K>=', res['mwin_domain_K'])


if __name__ == '__main__':
    main()
