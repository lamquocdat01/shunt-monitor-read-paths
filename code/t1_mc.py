#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""t1_mc.py -- Topic 22 / P1. Numerical check of T1 (P1/THEORY_22.md).

The Monte Carlo side does NOT use the variance formulas: each window average is computed from the
cumulative pulse function S(t), i.e. a direct interval intersection.

Decision rule, fixed BEFORE the first run (07-11-2026):
  R1  Rule of the prompt, verbatim: |analytic - MC| <= 2 SE(MC) in every cell, with the 5 seeds pooled.
      With several hundred cells this rule fails by chance even for a correct formula: under the
      normal approximation each cell exceeds 2 SE with probability 4.55 %. So the expected count is
      reported next to the observed count, and R1 is reported verbatim whatever it gives.
  R2  Every cell that exceeds 2 SE is re-run with independent seeds (base + 1000) and 25 times the draws,
      so the SE is 5 times smaller. A real error makes |z| grow about 5 times; a chance exceedance does not.
      R2 fails if |z| > 3 in the re-run. No cell is dropped.
  R3  Deterministic check with no sampling error: the same variance by dense midpoint quadrature over
      phase. Relative difference <= 1e-3 (or absolute <= 1e-9).

Usage:  python code/t1_mc.py --seed 22 --n-seeds 5
Writes: P1/t1_mc_results.json, P1/t1_mc_table.csv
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
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'P1'

TC = 68.10            # ms, INA219 128-sample conversion (rig_spec.md, pulse_fw adc_time_us, CONFIG 0x3FFF)
TR = 2 * TC           # ms, MODE 111: shunt then bus, CNVR-synchronous read in pulse_fw
W_GRID = [0.5, 1, 2, 4, 6.81, 8, 13.62, 17.025, 27.24, 34.05, 40.86, 51.075, 61.29, 68.10, 74.91,
          85.125, 102.15, 136.2, 170.25, 204.3, 272.4, 300.0]
D_GRID = [0.05, 0.10, 0.25]
N_GRID = [16, 440]    # 440 windows = 60 s at 136.2 ms
N1_GRID = [1, 10]     # pulses, M3
TS, TG, NW = 0.1364, 0.8185, 512      # ms, INA3221 from rig_spec.md
W_COMB = [0.1, 0.2, 0.40925, 0.8185, 1.637, 3.274, 13.096, 52.384, 209.536, 419.072]
TREAD = 1222 * TG     # nearest integer multiple of Tg to the 1 s log
NREAD = 8
Z2 = 2.0
TOL = 1e-13          # absolute, rounding level of the B4 finite sums


def S(t, w, P):
    q = np.floor(t / P)
    return q * w + np.minimum(t - q * P, w)


def m1_m2(rng, w, P, Tc, Tr, N, M, chunk=2000):
    e1, e2 = [], []
    D = w / P
    k = np.arange(N) * Tr
    for i in range(0, M, chunk):
        t0 = rng.random(min(chunk, M - i))[:, None] * P
        t = t0 + k
        y = (S(t + Tc, w, P) - S(t, w, P)) / Tc
        eps = y.mean(axis=1) - D
        zeta = (S(t0[:, 0] + N * Tr, w, P) - S(t0[:, 0], w, P)) / (N * Tr) - D
        e1.append(eps)
        e2.append(eps - zeta)
    return np.concatenate(e1), np.concatenate(e2)


def m3(rng, w, P, n, Tc, Tr, M, chunk=4000):
    Sp = (n - 1) * P + w
    kmin = -int(math.ceil(Tc / Tr)) - 1
    kmax = int(math.ceil(Sp / Tr)) + 1
    k = np.arange(kmin, kmax + 1) * Tr
    out = []
    for i in range(0, M, chunk):
        th = rng.random(min(chunk, M - i))[:, None] * Tr
        t = th + k
        a = S(np.clip(t, 0, Sp), w, P)
        b = S(np.clip(t + Tc, 0, Sp), w, P)
        out.append((Tr / Tc) * (b - a).sum(axis=1) / (n * w) - 1)
    return np.concatenate(out)


def comb(rng, w, P, Ts, Tg, Nw, Tread, Nread, M, chunk=200):
    """Register = mean of Nw comb slots; host reads Nread registers spaced Tread."""
    D = w / P
    idx = (np.arange(Nread)[:, None] * Tread + np.arange(Nw)[None, :] * Tg).ravel()
    out = []
    for i in range(0, M, chunk):
        t0 = rng.random(min(chunk, M - i))[:, None] * P
        t = t0 + idx
        out.append(((S(t + Ts, w, P) - S(t, w, P)) / Ts).mean(axis=1) - D)
    return np.concatenate(out)


def mwin(rng, w, P, n, Tc, Tr, M):
    """Protocol estimator: only windows entirely inside [first rise, last fall]; reference = sum_on/span."""
    Sp = (n - 1) * P + w
    th = rng.random(M) * Tr
    K = np.floor((Sp - Tc - th) / Tr).astype(int) + 1
    Kmax = int(K.max())
    out = np.empty(M)
    k = np.arange(Kmax) * Tr
    for i0 in range(0, M, 2000):
        i1 = min(i0 + 2000, M)
        t = th[i0:i1, None] + k
        y = (S(t + Tc, w, P) - S(t, w, P)) / Tc
        mask = np.arange(Kmax)[None, :] < K[i0:i1, None]
        out[i0:i1] = (y * mask).sum(axis=1) / K[i0:i1]
    return out / (n * w / Sp) - 1


def avg_tr_sampler(rng, M, w, P):
    """Tr uniform over one load period; N = 64 windows."""
    out = np.empty(M)
    k = np.arange(64)
    for i0 in range(0, M, 2000):
        i1 = min(i0 + 2000, M)
        tr = TR + rng.random(i1 - i0)[:, None] * P
        t = rng.random(i1 - i0)[:, None] * P + k * tr
        out[i0:i1] = ((S(t + TC, w, P) - S(t, w, P)) / TC).mean(axis=1) - w / P
    return out


def avg_p_sampler(rng, M, w, P, nn=16):
    """P uniform over one Tr; finite train of nn pulses."""
    out = np.empty(M)
    for i0 in range(0, M, 500):
        i1 = min(i0 + 500, M)
        pp = P + rng.random(i1 - i0) * TR
        th = rng.random(i1 - i0) * TR
        Sp = (nn - 1) * pp + w
        kmax = int(math.ceil(Sp.max() / TR)) + 2
        k = np.arange(-2, kmax + 1) * TR
        t = th[:, None] + k
        pc = pp[:, None]
        ta = np.clip(t, 0, Sp[:, None])
        tb = np.clip(t + TC, 0, Sp[:, None])
        qa, qb = np.floor(ta / pc), np.floor(tb / pc)
        a = qa * w + np.minimum(ta - qa * pc, w)
        b = qb * w + np.minimum(tb - qb * pc, w)
        out[i0:i1] = (TR / TC) * (b - a).sum(axis=1) / (nn * w) - 1
    return out


def vi_sampler(rng, M, w, P, dv=0.02):
    D = w / P
    t0 = rng.random(M)[:, None] * P
    t = t0 + np.arange(64) * TR
    fi = (S(t + TC, w, P) - S(t, w, P)) / TC
    fv = (S(t + 2 * TC, w, P) - S(t + TC, w, P)) / TC
    return ((1.0 + dv - dv * fv) * fi).mean(axis=1) / (D * 1.0) - 1


def var_se(x):
    """Sample variance and its standard error from the sample 4th moment."""
    m = x.mean()
    d = x - m
    v = float((d ** 2).mean())
    m4 = float((d ** 4).mean())
    return v * len(x) / (len(x) - 1), math.sqrt(max(m4 - v ** 2, 0.0) / len(x))


class Book:
    def __init__(self):
        self.rows = []

    def add(self, test, cell, analytic, mc, se, seeds_lo, seeds_hi, tol=TOL):
        # A null cell has variance 0 up to rounding (for example a window covering whole periods).
        # There the SE is itself rounding noise, so z carries no information: it is flagged and set to 0.
        null = abs(mc - analytic) <= tol
        z = 0.0 if (null or se == 0) else (mc - analytic) / se
        ok = null or abs(mc - analytic) <= Z2 * se
        self.rows.append(dict(test=test, **cell, analytic=analytic, mc=mc, se=se, z=z, null_cell=bool(null),
                              seed_min=seeds_lo, seed_max=seeds_hi, within_2se=bool(ok)))
        return ok


def pooled_var(samples):
    x = np.concatenate(samples)
    v, se = var_se(x)
    per = [var_se(s)[0] for s in samples]
    return v, se, min(per), max(per)


def pooled_mean(samples):
    x = np.concatenate(samples)
    per = [float(s.mean()) for s in samples]
    return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x))), min(per), max(per)


def run_var_cell(book, test, cell, analytic, sampler, seeds, draws):
    samples = [sampler(np.random.default_rng([s, abs(hash_cell(test, cell))]), draws) for s in seeds]
    v, se, lo, hi = pooled_var(samples)
    book.add(test, cell, analytic, v, se, lo, hi)
    return samples


def hash_cell(test, cell):
    """Stable across runs (Python's hash() is salted)."""
    s = test + json.dumps(cell, sort_keys=True)
    h = 0
    for ch in s:
        h = (h * 131 + ord(ch)) % 2_147_483_647
    return h


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True, help='first seed')
    ap.add_argument('--n-seeds', type=int, default=5)
    ap.add_argument('--draws', type=int, default=20000)
    args = ap.parse_args()
    if args.n_seeds < 5:
        sys.exit('at least 5 seeds')
    seeds = [args.seed + i for i in range(args.n_seeds)]
    t_start = time.time()
    book = Book()
    samplers = {}
    OUT.mkdir(exist_ok=True)

    # ------------------------------------------- R3 + closed-form cross-checks, no sampling ------
    det = []
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            th = (np.arange(400000) + 0.5) / 400000 * P
            y = (S(th + TC, w, P) - S(th, w, P)) / TC - D
            v_quad = float((y ** 2).mean())
            v_lem1 = tm.sigma1_sq(w, P, TC)
            v_lem2 = float(tm.cov_f(0.0, w, P, TC))
            v_xd = tm.sigma1_xD(w / TC, D) ** 2
            max_scan = float(np.abs(y).max())
            det.append(dict(w=w, D=D, x=w / TC, var_lemma1=v_lem1, var_lemma2=v_lem2, var_xD=v_xd,
                            var_quadrature=v_quad, worst_formula=tm.worst_single(w, P, TC),
                            worst_scan=max_scan))
    det_m = []
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            for N in N_GRID:
                K = 40000 if N == 440 else 200000
                th = (np.arange(K) + 0.5) / K * P
                k = np.arange(N) * TR
                acc = np.zeros(K)
                acc2 = np.zeros(K)
                for j in range(0, K, 4000):
                    t = th[j:j + 4000, None] + k
                    acc[j:j + 4000] = ((S(t + TC, w, P) - S(t, w, P)) / TC).mean(axis=1) - D
                    z = (S(th[j:j + 4000] + N * TR, w, P) - S(th[j:j + 4000], w, P)) / (N * TR) - D
                    acc2[j:j + 4000] = acc[j:j + 4000] - z
                v1, v2 = float((acc ** 2).mean()), float((acc2 ** 2).mean())
                det_m.append(dict(w=w, D=D, N=N, m1_formula=tm.var_m1(w, P, TC, TR, N),
                                  m1_quad=v1, m1_series=tm.var_m1_series(w, P, TC, TR, N),
                                  m2_formula=tm.var_m2(w, P, TC, TR, N), m2_quad=v2))
    det_n = []
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            for n in N1_GRID:
                # phase quadrature over one Tr, direct overlaps
                K = 40000
                Sp = (n - 1) * P + w
                kmin, kmax = -2, int(math.ceil(Sp / TR)) + 2
                k = np.arange(kmin, kmax + 1) * TR
                th = (np.arange(K) + 0.5) / K * TR
                t = th[:, None] + k
                rel = (TR / TC) * (S(np.clip(t + TC, 0, Sp), w, P) - S(np.clip(t, 0, Sp), w, P)).sum(axis=1) / (n * w) - 1
                det_n.append(dict(w=w, D=D, n=n, rv_formula=tm.rvn(w, P, n, TC, TR),
                                  rv_series=tm.rvn_series(w, P, n, TC, TR),
                                  rv_quad=float((rel ** 2).mean()), mean_quad=float(rel.mean()),
                                  worst_scan=float(np.abs(rel).max()),
                                  worst_bound=tm.worst_rel_train(w, TC, TR),
                                  rv1_closed=tm.rv1(w, TC, TR) if n == 1 else None,
                                  rv1_half=tm.rv1_half(w / TC) if n == 1 else None))

    def rel_ok(a, b, tol=1e-3, abstol=1e-11):
        return abs(a - b) <= max(tol * max(abs(a), abs(b)), abstol)

    r3 = dict(
        n_single=len(det),
        single_fail=[d for d in det if not (rel_ok(d['var_lemma1'], d['var_quadrature'])
                                            and rel_ok(d['var_lemma2'], d['var_quadrature'])
                                            and rel_ok(d['var_xD'], d['var_quadrature'])
                                            and rel_ok(d['worst_formula'], d['worst_scan']))],
        n_windows=len(det_m),
        windows_fail=[d for d in det_m if not (rel_ok(d['m1_formula'], d['m1_quad'])
                                               and rel_ok(d['m2_formula'], d['m2_quad'])
                                               and rel_ok(d['m1_series'], d['m1_quad'], tol=5e-3, abstol=1e-7))],
        n_train=len(det_n),
        train_fail=[d for d in det_n if not (rel_ok(d['rv_formula'], d['rv_quad'])
                                             and rel_ok(d['rv_series'], d['rv_quad'], tol=5e-3, abstol=1e-7)
                                             and abs(d['mean_quad']) < 1e-6
                                             and d['worst_scan'] <= d['worst_bound'] + 1e-6)],
        train_bound_tight=[dict(w=d['w'], D=d['D'], n=d['n'], ratio=d['worst_scan'] / d['worst_bound'])
                           for d in det_n if d['n'] == 1 and d['worst_bound'] > 0][:22],
        rv1_closed_fail=[d for d in det_n if d['n'] == 1
                         and not (rel_ok(d['rv1_closed'], d['rv_quad']) and rel_ok(d['rv1_half'], d['rv_quad']))],
    )
    r3['max_rel_diff_single'] = max(abs(d['var_lemma1'] - d['var_quadrature']) / max(d['var_quadrature'], 1e-30) for d in det)
    r3['max_rel_diff_m2'] = max(abs(d['m2_formula'] - d['m2_quad']) / max(d['m2_quad'], 1e-12) for d in det_m)
    r3['pass'] = not (r3['single_fail'] or r3['windows_fail'] or r3['train_fail'] or r3['rv1_closed_fail'])
    print('R3', r3['pass'], {k: (len(v) if isinstance(v, list) else v) for k, v in r3.items()}, flush=True)

    # ---------------------------------------------------------------- Monte Carlo ---------------
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            base = dict(w_ms=w, D=D, x=round(w / TC, 5), P_ms=round(P, 5), rho=round(TR / P, 5))
            for N in N_GRID:
                cell = dict(base, N=N)
                draws = args.draws if N == 16 else max(args.draws // 2, 2000)
                res = [m1_m2(np.random.default_rng([s, hash_cell('M12', cell)]), w, P, TC, TR, N, draws) for s in seeds]
                m1 = [r[0] for r in res]
                m2 = [r[1] for r in res]
                a, se, lo, hi = pooled_mean(m1)
                book.add('T1a_mean_M1', cell, 0.0, a, se, lo, hi)
                a, se, lo, hi = pooled_mean(m2)
                book.add('T1a_mean_M2', cell, 0.0, a, se, lo, hi)
                v, se, lo, hi = pooled_var(m1)
                book.add('T1b_var_M1', cell, tm.var_m1(w, P, TC, TR, N), v, se, lo, hi)
                v, se, lo, hi = pooled_var(m2)
                book.add('T1b_var_M2', cell, tm.var_m2(w, P, TC, TR, N), v, se, lo, hi)
            for n in N1_GRID:
                cell = dict(base, n=n)
                sm = [m3(np.random.default_rng([s, hash_cell('M3', cell)]), w, P, n, TC, TR, args.draws) for s in seeds]
                v, se, lo, hi = pooled_var(sm)
                book.add('T1b_var_M3', cell, tm.rvn(w, P, n, TC, TR), v, se, lo, hi)
                a, se, lo, hi = pooled_mean(sm)
                book.add('T1a_mean_M3', cell, 0.0, a, se, lo, hi)
            print('cell', D, w, round(time.time() - t_start), flush=True)

    # detuning average: T1b(iii). Tr uniform over one P (fixed P, w), or P uniform over one Tr (fixed w, Tr)
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            if P <= TR:
                cell = dict(w_ms=w, D=D, x=round(w / TC, 5), P_ms=round(P, 5), N=64, avg='Tr')

                run_var_cell(book, 'T1b_avg_Tr', cell, tm.sigma1_sq(w, P, TC) / 64,
                             lambda rng, M, w=w, P=P: avg_tr_sampler(rng, M, w, P), seeds, args.draws)
            else:
                nn = 16
                cell = dict(w_ms=w, D=D, x=round(w / TC, 5), P_ms=round(P, 5), n=nn, avg='P')

                run_var_cell(book, 'T1b_avg_P', cell, tm.rv1(w, TC, TR) / nn,
                             lambda rng, M, w=w, P=P: avg_p_sampler(rng, M, w, P), seeds, args.draws // 2)
    print('avg done', round(time.time() - t_start), flush=True)

    # T1d comb
    comb_cells = []
    for D in D_GRID:
        for w in W_COMB:
            comb_cells.append((w, w / D))
    # exact comb resonances: P = Tg/a, a not a multiple of 6, and one null a = 6
    for a in (1, 2, 3):
        comb_cells.append((0.25 * TG / a, TG / a))
    comb_cells.append((0.25 * TG / 6, TG / 6))
    for w, P in comb_cells:
        D = w / P
        for Nread in (1, NREAD):
            cell = dict(w_ms=round(w, 6), D=round(D, 6), P_ms=round(P, 6), Nread=Nread)
            draws = args.draws // 5 if Nread == 1 else args.draws // 40
            an = tm.var_comb(w, P, TS, TG, NW, TREAD, Nread)
            run_var_cell(book, 'T1d_var_comb', cell, an, lambda rng, M, w=w, P=P, nr=Nread:
                         comb(rng, w, P, TS, TG, NW, TREAD, nr, M), seeds, draws)
    print('comb done', round(time.time() - t_start), flush=True)
    finite = [dict(w=w, P=P, finite_sum=tm.var_m1(w, P, TS, TG, NW), series=tm.var_comb(w, P, TS, TG, NW))
              for w, P in comb_cells]
    comb_check = dict(n=len(finite), max_abs_diff=max(abs(f['finite_sum'] - f['series']) for f in finite))

    # MWIN edge term
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            n = int(round(60000 / P))
            S_ms = (n - 1) * P + w
            if n < 2 or S_ms < 4 * TR:
                continue
            cell = dict(w_ms=w, D=D, n=n, x=round(w / TC, 5))
            samples = [mwin(np.random.default_rng([s, hash_cell('MW', cell)]), w, P, n, TC, TR, args.draws // 2) for s in seeds]
            a, se, lo, hi = pooled_mean(samples)
            book.add('edge_alpha_MWIN', cell, tm.edge_alpha(w, P, n, TC), a, se, lo, hi)
    print('edge done', round(time.time() - t_start), flush=True)

    # T1a(iii), T1c: rational cases, pointwise identity + worst case, no sampling
    rational = []
    for D in D_GRID:
        for (a, b) in [(1, 1), (3, 1), (5, 1), (2, 1), (1, 2), (3, 2), (1, 3), (2, 3), (1, 4), (1, 5), (2, 5), (1, 6), (1, 8), (5, 7)]:
            P = TR * b / a
            w = D * P
            th = (np.arange(200001) + 0.5) / 200001 * P
            k = np.arange(b) * TR
            t = th[:, None] + k
            direct = ((S(t + TC, w, P) - S(t, w, P)) / TC).mean(axis=1) - D
            formula = tm.eps_rational(th, w, P, TC, b)
            rational.append(dict(a=a, b=b, D=D, w_ms=w, x=w / TC, max_pointwise_diff=float(np.abs(direct - formula).max()),
                                 worst_formula=tm.worst_rational(w, P, TC, b), worst_scan=float(np.abs(direct).max()),
                                 var_formula=tm.var_rational(w, P, TC, b), var_quad=float((direct ** 2).mean()),
                                 var_m1_large_N=tm.var_m1(w, P, TC, TR, b * 40),
                                 universal_bound=TR ** 2 / (4 * a ** 2 * TC * w)))
    rat_pass = all(r['max_pointwise_diff'] < 1e-9 and abs(r['worst_formula'] - r['worst_scan']) < 1e-4 + 1e-3 * r['worst_formula']
                   and rel_ok(r['var_formula'], r['var_quad']) and rel_ok(r['var_formula'], r['var_m1_large_N'])
                   and r['worst_scan'] / r['D'] <= r['universal_bound'] + 1e-6 for r in rational)

    # T1a(ii): fixed phase, irrational ratio, Koksma check
    golden = (math.sqrt(5) - 1) / 2
    koksma = []
    for D in D_GRID:
        P = TR / golden
        w_use = D * P
        rng = np.random.default_rng([seeds[0], 7, int(D * 100)])
        tv = 2 * tm_range(w_use, P, TC)
        for N in [10, 100, 1000, 10000, 100000]:
            k = np.arange(N) * TR
            worst, ratio = 0.0, 0.0
            for th0 in rng.random(16) * P:
                t = th0 + k
                e = float(((S(t + TC, w_use, P) - S(t, w_use, P)) / TC).mean() - D)
                u = np.sort((t / P) % 1.0)
                i = np.arange(1, N + 1)
                dstar = float(max(np.max(i / N - u), np.max(u - (i - 1) / N)))
                worst = max(worst, abs(e))
                ratio = max(ratio, abs(e) / (tv * dstar))
            koksma.append(dict(D=D, N=N, worst_abs=worst, N_times_worst=N * worst, koksma_ratio=ratio))

    # V*I product term
    vi = []
    dv = 0.02
    for D in D_GRID:
        for w in W_GRID:
            P = w / D
            samples = [vi_sampler(np.random.default_rng([s, hash_cell('VI', dict(w=w, D=D))]), args.draws, w, P, dv) for s in seeds]
            a, se, lo, hi = pooled_mean(samples)
            book.add('VI_bias', dict(w_ms=w, D=D, x=round(w / TC, 5)), tm.vi_bias(w, P, TC, dv), a, se, lo, hi)
    print('vi done', round(time.time() - t_start), flush=True)

    # ---------------------------------------------------------- R1 + R2 --------------------------
    rows = book.rows
    n_cells = len(rows)
    bad = [r for r in rows if not r['within_2se']]
    print('R1 cells', n_cells, 'exceed 2SE', len(bad), 'expected', round(0.0455 * n_cells, 1), flush=True)
    r2 = []
    seeds2 = [args.seed + 1000 + i for i in range(args.n_seeds)]
    for i, r in enumerate(bad):
        res = recheck(r, seeds2, args.draws)
        r2.append(res)
        print('R2', i + 1, '/', len(bad), r['test'], r.get('w_ms'), r.get('D'), round(res['z1'], 2), round(res['z2'], 2), round(time.time() - t_start), flush=True)
    r2_fail = [x for x in r2 if not abs(x['z2']) <= 3]
    per_test = {}
    for r in rows:
        p = per_test.setdefault(r['test'], dict(cells=0, exceed=0, max_abs_z=0.0))
        p['cells'] += 1
        p['exceed'] += 0 if r['within_2se'] else 1
        p['max_abs_z'] = max(p['max_abs_z'], abs(r['z']))
    zs = np.array([r['z'] for r in rows if not r['null_cell']])

    payload = dict(
        config=dict(Tc_ms=TC, Tr_ms=TR, source_Tc='rig_spec.md; pulse_fw adc_time_us table; CONFIG 0x3FFF',
                    W_GRID_ms=W_GRID, D_GRID=D_GRID, N_GRID=N_GRID, N1_GRID=N1_GRID, seeds=seeds, seeds_recheck=seeds2,
                    draws_per_seed=args.draws, Ts_ms=TS, Tg_ms=TG, Nw=NW, Tread_ms=TREAD, Nread=NREAD,
                    runtime_s=round(time.time() - t_start, 1)),
        R1=dict(rule='|analytic-MC| <= 2 SE in every cell, 5 seeds pooled', cells=n_cells, exceed=len(bad), null_cells=n_cells - len(zs),
                expected_by_chance=round(0.0455 * n_cells, 1), verbatim_pass=len(bad) == 0, per_test=per_test,
                z_mean=float(zs.mean()), z_sd=float(zs.std()), z_max_abs=float(np.abs(zs).max()),
                frac_within_1=float((np.abs(zs) <= 1).mean()), frac_within_2=float((np.abs(zs) <= 2).mean()),
                expected_max_abs_z_note='for %d independent normal z the median of the maximum is about %.2f' % (len(zs), float(np.sqrt(2 * np.log(len(zs) / np.log(2)))))),
        R2=dict(rule='re-run each exceeding cell with new seeds and 25x draws; fail if |z| > 3', cells=len(r2),
                fail=len(r2_fail), detail=r2),
        R3=r3,
        rational=dict(n=len(rational), passed=bool(rat_pass), detail=rational),
        koksma=koksma,
        comb_finite_vs_series=comb_check,
    )
    (OUT / 't1_mc_results.json').write_text(json.dumps(payload, indent=1), encoding='utf-8')
    with open(OUT / 't1_mc_table.csv', 'w', newline='', encoding='utf-8') as f:
        keys = ['test', 'w_ms', 'D', 'x', 'P_ms', 'rho', 'N', 'n', 'Nread', 'avg', 'analytic', 'mc', 'se', 'z', 'seed_min', 'seed_max', 'null_cell', 'within_2se']
        wr = csv.DictWriter(f, keys, extrasaction='ignore')
        wr.writeheader()
        wr.writerows(rows)
    print('done', round(time.time() - t_start), 'R1 exceed', len(bad), 'R2 fail', len(r2_fail), 'R3', r3['pass'], 'rational', rat_pass)


def tm_range(w, P, Tc):
    """f_max - f_min of one window average."""
    r = math.fmod(Tc, P)
    return (min(r, w) - max(0.0, r + w - P)) / Tc


def recheck(r, seeds2, draws):
    """R2: independent seeds, 25 x the draws per seed of the first pass, every test type."""
    t = r['test']
    w, D = r.get('w_ms'), r.get('D')
    key = 'R2' + t + json.dumps({k: r.get(k) for k in ('w_ms', 'D', 'P_ms', 'N', 'n', 'Nread')}, sort_keys=True)
    if t in ('T1a_mean_M1', 'T1a_mean_M2', 'T1b_var_M1', 'T1b_var_M2'):
        N, P = r['N'], w / D
        each = 25 * (draws if N == 16 else max(draws // 2, 2000))
        res = [m1_m2(np.random.default_rng([s, hash_cell(key, {})]), w, P, TC, TR, N, each, chunk=500) for s in seeds2]
        x = np.concatenate([q[0 if t.endswith('M1') else 1] for q in res])
    elif t in ('T1a_mean_M3', 'T1b_var_M3'):
        x = np.concatenate([m3(np.random.default_rng([s, hash_cell(key, {})]), w, w / D, r['n'], TC, TR, 25 * draws) for s in seeds2])
    elif t == 'edge_alpha_MWIN':
        x = np.concatenate([mwin(np.random.default_rng([s, hash_cell(key, {})]), w, w / D, r['n'], TC, TR, 25 * (draws // 2)) for s in seeds2])
    elif t == 'T1b_avg_Tr':
        x = np.concatenate([avg_tr_sampler(np.random.default_rng([s, hash_cell(key, {})]), 25 * draws, w, w / D) for s in seeds2])
    elif t == 'T1b_avg_P':
        x = np.concatenate([avg_p_sampler(np.random.default_rng([s, hash_cell(key, {})]), 25 * (draws // 2), w, w / D) for s in seeds2])
    elif t == 'T1d_var_comb':
        nr = r['Nread']
        each = 25 * (draws // 5 if nr == 1 else draws // 40)
        x = np.concatenate([comb(np.random.default_rng([s, hash_cell(key, {})]), w, r['P_ms'], TS, TG, NW, TREAD, nr, each) for s in seeds2])
    elif t == 'VI_bias':
        P = w / D
        each = 25 * draws
        x = np.concatenate([np.concatenate([vi_sampler(np.random.default_rng([s, hash_cell(key, {}), j]), min(4000, each - j), w, P)
                                            for j in range(0, each, 4000)]) for s in seeds2])
    else:
        raise ValueError(t)
    if t.startswith('T1b') or t.startswith('T1d'):
        v, se = var_se(x)
        return dict(test=t, w_ms=w, D=D, N=r.get('N'), n=r.get('n'), Nread=r.get('Nread'), analytic=r['analytic'], mc1=r['mc'], se1=r['se'],
                    mc2=v, se2=se, z1=r['z'], z2=(v - r['analytic']) / se if se else 0.0, draws2=len(x))
    m = float(x.mean())
    se = float(x.std(ddof=1) / math.sqrt(len(x)))
    return dict(test=t, w_ms=w, D=D, N=r.get('N'), n=r.get('n'), Nread=r.get('Nread'), analytic=r['analytic'], mc1=r['mc'], se1=r['se'],
                mc2=m, se2=se, z1=r['z'], z2=(m - r['analytic']) / se if se else 0.0, draws2=len(x))


if __name__ == '__main__':
    main()
