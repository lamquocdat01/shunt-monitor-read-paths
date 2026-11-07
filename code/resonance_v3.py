#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""resonance_v3.py -- Topic 22 / P1c (fix R-M1 of P1/PROOF_CHECK_22_R.md). Resonance set and K_min, version 3.

Replaces t1b_v2.k_min (P1b, renamed t1b_v2.k_min_v2, kept verbatim) and e1_host.beats (b <= 8, kept).

Definitions (THEORY_22_v3 §4.3)
  rho = Tr/P, tau = Tc/P, N windows.
  Resonant weight of order b:  W_b = sum_{m in bZ, m != 0} |c_m|^2 sinc^2(m tau)  (= variance of the window average of the
      b-fold periodised pulse train).  Closed form (Lemma 1 on the circle P/b):
          W_b = overlap_var(Tc, w, P/b) / (b Tc)^2,          W_1 = sigma1^2.
  Upper bound used to stop the search:  |c_m|^2 <= 1/(pi m)^2,  sinc^2(m tau) <= 1/(pi m tau)^2,  sum_j j^-4 = pi^4/90
          =>  W_b <= 2 sum_j 1/(pi^4 tau^2 j^4 b^4) = 1/(45 tau^2 b^4).
  A resonance qualifies if W_b >= frac * sigma1^2 / N  (frac = 1/4, unchanged from P1b).
  b runs to b_stop = max(64, ceil(16/rho), b_bound), b_bound = smallest b with 1/(45 tau^2 b^4) < frac sigma1^2/N.
  For b > b_bound no resonance can qualify, so the qualifying set is COMPLETE (not a heuristic cut).
  K_b = N |b rho - round(b rho)|  (round(b rho) = 0 is allowed: the slow case P >> N Tr / b).
  K_min = min over qualifying b.  Unlocked iff K_min >= sqrt(N)/pi.
"""
import math

import numpy as np

FRAC = 0.25
B_FLOOR = 64
B_MULT = 16.0
B_CAP = 2_000_000


def overlap_var_vec(length, width, period):
    """Vectorised t1_model.overlap_var: variance of the overlap of an arc `length` with an arc `width` on a circle
    `period` (array), uniform relative offset."""
    period = np.asarray(period, dtype=float)

    def fold(a):
        r = np.mod(a, period)
        return np.minimum(r, period - r)

    r, a = fold(length), fold(width)
    lo, hi = np.minimum(r, a), np.maximum(r, a)
    return lo ** 2 * (hi / period - lo / (3 * period) - (hi / period) ** 2)


def weights(w, P, Tc, b):
    """W_b for an array of orders b (closed form)."""
    b = np.asarray(b, dtype=float)
    return overlap_var_vec(Tc, w, P / b) / (b * Tc) ** 2


def wb_upper(P, Tc, b):
    tau = Tc / P
    return 1.0 / (45.0 * tau ** 2 * np.asarray(b, dtype=float) ** 4)


def b_stop(w, P, Tc, Tr, N, frac=FRAC):
    rho = Tr / P
    s1 = float(weights(w, P, Tc, [1])[0])
    thr = frac * s1 / N
    if thr <= 0:
        return None, s1, thr
    tau = Tc / P
    bb = int(math.floor((1.0 / (45.0 * tau ** 2 * thr)) ** 0.25)) + 1
    return int(min(B_CAP, max(B_FLOOR, math.ceil(B_MULT / rho), bb))), s1, thr


def k_min_v3(w, P, Tc, Tr, N, frac=FRAC):
    """-> dict(K, a, b, W_b, b_stop, n_qual, sigma1_sq, thr). K = inf when sigma1 = 0 (no aliasing possible)."""
    bs, s1, thr = b_stop(w, P, Tc, Tr, N, frac)
    if bs is None:
        return dict(K=math.inf, a=None, b=None, W_b=0.0, b_stop=0, n_qual=0, sigma1_sq=s1, thr=thr, capped=False)
    b = np.arange(1, bs + 1, dtype=float)
    W = weights(w, P, Tc, b)
    rho = Tr / P
    a = np.round(b * rho)
    K = N * np.abs(b * rho - a)
    ok = W >= thr
    if not ok.any():
        return dict(K=math.inf, a=None, b=None, W_b=0.0, b_stop=bs, n_qual=0, sigma1_sq=s1, thr=thr, capped=bs >= B_CAP)
    i = int(np.argmin(np.where(ok, K, np.inf)))
    return dict(K=float(K[i]), a=int(a[i]), b=int(b[i]), W_b=float(W[i]), b_stop=bs, n_qual=int(ok.sum()), sigma1_sq=s1,
                thr=thr, capped=bs >= B_CAP)


def k_min_v3_tuple(w, P, Tc, Tr, N):
    """Same call shape as t1b_v2.k_min_v2: -> (K_min, (a, b))."""
    r = k_min_v3(w, P, Tc, Tr, N)
    return r['K'], (None if r['b'] is None else (r['a'], r['b']))
