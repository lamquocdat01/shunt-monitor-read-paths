#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""t1_model.py -- Topic 22 / P1. Closed forms of T1 (P1/THEORY_22.md). Pure functions, no I/O, no RNG.

Notation (all times in the same unit):
  w, P, D = w/P     rectangular pulse train s(t) = 1 on [0, w) mod P
  Tc, Tr            boxcar window length, window repetition period, Tc <= Tr
  N                 number of windows;  n  number of pulses of a finite train

Estimators:
  M1  eps_N = (1/N) sum_k f(t0 + k Tr) - D            periodic train, reference = long-run mean
  M2  eps_E = eps_N - zeta, zeta = (1/(N Tr)) int_{t0}^{t0+N Tr} (s - D) dt
                                                      periodic train, reference = energy in the same interval
  M3  rel_n = (Tr/Tc) * overlap(train, comb) / (n w) - 1   finite train, every window counted
"""
import math

import numpy as np


# ------------------------------------------------------------------ Lemma 1 --
def folded(a, period):
    """Distance from a to the nearest integer multiple of `period`."""
    r = math.fmod(a, period)
    if r < 0:
        r += period
    return min(r, period - r)


def overlap_var(length, width, period):
    """Variance of the overlap of a window `length` with a pulse `width` on a circle `period`,
    uniform relative offset (Lemma 1). Whole periods contribute a constant and drop out."""
    r, a = folded(length, period), folded(width, period)
    l_, h = min(r, a), max(r, a)
    return l_ ** 2 * (h / period - l_ / (3 * period) - (h / period) ** 2)


def overlap_dev(length, width, period):
    """Largest absolute deviation of that overlap from its mean (Lemma 1)."""
    r, a = folded(length, period), folded(width, period)
    l_, h = min(r, a), max(r, a)
    return l_ * (1 - h / period)


def sigma1_sq(w, P, Tc):
    """Var f(U): variance of one window average (absolute, unit of Delta P squared)."""
    return overlap_var(Tc, w, P) / Tc ** 2


def sigma1_xD(x, D):
    """The same in dimensionless form, x = w/Tc."""
    def nd(v):
        f = v - math.floor(v)
        return min(f, 1 - f)
    r, a = nd(D / x), min(D, 1 - D)
    L_, H = min(r, a), max(r, a)
    return (x / D) * L_ * math.sqrt(max(H * (1 - H) - L_ / 3, 0.0))


def worst_single(w, P, Tc):
    """max_u |f(u) - D| for one window."""
    return overlap_dev(Tc, w, P) / Tc


# ------------------------------------------------------------------ Lemma 2 --
def _frac(x):
    return x - np.floor(x)


def _b4(x):
    return x ** 4 - 2 * x ** 3 + x ** 2 - 1.0 / 30


def _b2(x):
    return x ** 2 - x + 1.0 / 6


def F2(u, P, D):
    """Second antiderivative of the autocovariance R_s, periodic and zero mean."""
    x = np.asarray(u, dtype=float) / P
    return P ** 2 / 12 * (_b4(_frac(x)) - 0.5 * _b4(_frac(x + D)) - 0.5 * _b4(_frac(x - D)))


def Rs(u, P, D):
    x = np.asarray(u, dtype=float) / P
    return _b2(_frac(x)) - 0.5 * _b2(_frac(x + D)) - 0.5 * _b2(_frac(x - D))


def rect_int(a, A, b, B, P, D):
    """int_{x=a}^{a+A} int_{y=b}^{b+B} R_s(x - y) dy dx."""
    return (F2(a + A - b, P, D) - F2(a - b, P, D)
            - F2(a + A - b - B, P, D) + F2(a - b - B, P, D))


def cov_f(delta, w, P, Tc):
    """C_f(delta) = Cov(f(U), f(U + delta))."""
    D = w / P
    return (F2(delta + Tc, P, D) + F2(delta - Tc, P, D) - 2 * F2(delta, P, D)) / Tc ** 2


# ------------------------------------------------------------------ T1b, M1 --
def var_m1(w, P, Tc, Tr, N):
    lags = np.arange(1, N)
    c0 = float(cov_f(0.0, w, P, Tc))
    if N == 1:
        return c0
    cl = cov_f(lags * Tr, w, P, Tc)
    return float((c0 + 2 * np.sum((1 - lags / N) * cl)) / N)


def var_zeta(w, P, Tr, N):
    D, L = w / P, N * Tr
    return float(rect_int(0, L, 0, L, P, D)) / L ** 2


def cov_m1_zeta(w, P, Tc, Tr, N):
    D, L = w / P, N * Tr
    k = np.arange(N) * Tr
    return float(np.sum(rect_int(k, Tc, 0.0, L, P, D))) / (N * Tc * L)


def var_m2(w, P, Tc, Tr, N):
    """T1b exact: Var(Ehat - E) / (N Tr Delta P)^2."""
    return var_m1(w, P, Tc, Tr, N) + var_zeta(w, P, Tr, N) - 2 * cov_m1_zeta(w, P, Tc, Tr, N)


def var_m1_series(w, P, Tc, Tr, N, m_max=400000):
    """The Fourier form of var_m1, used only as a cross-check of the finite sum."""
    m = np.arange(1, m_max + 1, dtype=float)
    D, tau, rho = w / P, Tc / P, Tr / P
    c2 = (np.sin(np.pi * m * D) / (np.pi * m)) ** 2
    h2 = np.sinc(m * tau) ** 2
    return float(2 * np.sum(c2 * h2 * dirichlet2(m * rho, N)))


def dirichlet2(x, N):
    """|(1/N) sum_{k<N} exp(j 2 pi k x)|^2 = (sin(pi N x) / (N sin(pi x)))^2, value 1 at integers."""
    x = np.asarray(x, dtype=float)
    d = x - np.round(x)
    s = np.sin(np.pi * d)
    out = np.ones_like(d)
    ok = np.abs(s) > 1e-12
    out[ok] = (np.sin(np.pi * N * d[ok]) / (N * s[ok])) ** 2
    return out


# ------------------------------------------------------------------ T1b, M3 --
def rv1(w, Tc, Tr):
    """Relative variance of the energy of one pulse, uniform window phase."""
    return (Tr / (Tc * w)) ** 2 * overlap_var(w, Tc, Tr)


def rv1_half(x):
    """rv1 at Tr = 2 Tc as a function of x = w/Tc: (y/x)^2 (1 - 2y/3), y = dist(x, 2Z)."""
    y = folded(x, 2.0)
    return (y / x) ** 2 * (1 - 2 * y / 3)


def rvn(w, P, n, Tc, Tr):
    """Exact relative variance of a finite n-pulse train, every window counted."""
    eta = Tc / Tr

    def g(delta):
        return F2(delta + w, Tr, eta) + F2(delta - w, Tr, eta) - 2 * F2(delta, Tr, eta)

    tot = n * float(g(0.0))
    if n > 1:
        lags = np.arange(1, n)
        tot += 2 * float(np.sum((n - lags) * g(lags * P)))
    return (Tr / Tc) ** 2 * tot / (n * w) ** 2


def rvn_series(w, P, n, Tc, Tr, q_max=400000):
    q = np.arange(1, q_max + 1, dtype=float)
    return float(2 * np.sum(np.sinc(q * Tc / Tr) ** 2 * np.sinc(q * w / Tr) ** 2
                            * dirichlet2(q * P / Tr, n)))


def worst_rel_train(w, Tc, Tr):
    """T1c: bound on |Ehat - E| / E for ANY finite train with pulses of width w, any phase, any P."""
    return Tr / (Tc * w) * overlap_dev(w, Tc, Tr)


# ------------------------------------------------------------------ T1c, a/b --
def rational_params(w, P, Tc, b):
    """Folded train for rho = a/b: amplitude 1/b, width w_b, period P_b (T1a(iii))."""
    Pb = P / b
    q = math.floor(w / Pb + 1e-12)
    wb = w - q * Pb
    if wb < 1e-12 * P or Pb - wb < 1e-12 * P:
        wb = 0.0
    return Pb, wb, q


def eps_rational(u, w, P, Tc, b):
    """Exact error of a full cycle of b windows at phase u (T1a(iii))."""
    Pb, wb, q = rational_params(w, P, Tc, b)
    if wb == 0.0:
        return np.zeros_like(np.asarray(u, dtype=float))
    u = np.asarray(u, dtype=float)

    def Sb(t):
        k = np.floor(t / Pb)
        return k * wb + np.minimum(t - k * Pb, wb)

    return (Sb(u + Tc) - Sb(u)) / (b * Tc) - (wb / Pb) / b


def worst_rational(w, P, Tc, b):
    """max_u |eps| for rho = a/b (N a multiple of b)."""
    Pb, wb, _ = rational_params(w, P, Tc, b)
    if wb == 0.0:
        return 0.0
    r = math.fmod(Tc, Pb)
    Db = wb / Pb
    up = min(r, wb) - r * Db
    dn = r * Db - max(0.0, r + wb - Pb)
    return max(up, dn) / (b * Tc)


def var_rational(w, P, Tc, b):
    Pb, wb, _ = rational_params(w, P, Tc, b)
    if wb == 0.0:
        return 0.0
    return overlap_var(Tc, wb, Pb) / (b * Tc) ** 2


# ------------------------------------------------------------------ T1d --
def var_comb(w, P, Ts, Tg, Nw, Tread=None, Nread=1, tail=1e-9):
    """Comb + sliding mean + host reads: series with an explicit truncation rule.
    Var = sum_{m != 0} |c_m|^2 sinc^2(m Ts/P) |G_Nw(m Tg/P)|^2 |G_Nread(m Tread/P)|^2."""
    D = w / P
    tau = Ts / P
    # tail of 2 sum_{m>M} (1/(pi m))^2 (1/(pi m tau))^2 = 2 / (3 pi^4 tau^2 M^3) (upper bound)
    M = int(math.ceil((2 / (3 * math.pi ** 4 * tau ** 2 * tail)) ** (1 / 3))) + 1000
    M = min(M, 6_000_000)
    total, m0 = 0.0, 1
    while m0 <= M:
        m = np.arange(m0, min(m0 + 500000, M + 1), dtype=float)
        term = (np.sin(np.pi * m * D) / (np.pi * m)) ** 2 * np.sinc(m * tau) ** 2
        term = term * dirichlet2(m * Tg / P, Nw)
        if Nread > 1:
            term = term * dirichlet2(m * Tread / P, Nread)
        total += 2 * float(np.sum(term))
        m0 += 500000
    return total


# ---------------------------------------------------------- protocol terms --
def edge_alpha(w, P, n, Tc):
    """Expected alpha of the MWIN estimator (windows entirely inside [first rise, last fall]),
    with the reference duty taken as the firmware's sum_on/span.
    Uses E[sum]/E[K]; the remainder is O(1/K^2)."""
    S = (n - 1) * P + w
    if S <= Tc:
        return float('nan')
    j = np.arange(n)
    lo, hi = j * P, np.minimum(j * P + w, Tc)
    keep = hi > lo
    A = float(np.sum((hi[keep] - lo[keep]) - (hi[keep] ** 2 - lo[keep] ** 2) / (2 * Tc)))
    Dw = (n * w - 2 * A) / (S - Tc)
    return Dw / (n * w / S) - 1


def vi_bias(w, P, Tc, dv_over_von):
    """Relative bias of mean(Vhat * Ihat) with V converted in the window right after I,
    load switching between (V_on, I_on) and (V_off, 0): (dV/V_on) [(1-D) - C_f(Tc)/D]."""
    D = w / P
    return dv_over_von * ((1 - D) - float(cov_f(Tc, w, P, Tc)) / D)
