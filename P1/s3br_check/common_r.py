"""S3b-R (07-11-2026). Helpers for the independent re-check of THEORY_22_v2 §4.3, §6.1, §6.2.
Only P1/s3b_check/common.py (the S3b reviewer's own boxcar model) is imported. Nothing from code/t1b_v2.py.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 's3b_check'))
import common as C  # noqa: E402

TC_MS = 68.10
TR_MS = 2 * TC_MS
N_WIN = 441
K_UNLOCK = np.sqrt(N_WIN) / np.pi


def sigma1_abs(x, D):
    """One-window SD of f(U) in absolute units (fraction of 1). sigma1/D is the relative figure in the tables."""
    return C.sigma1(x, D)


def var_M1_vec(w, P, Tc, Tr, N, M=4000):
    """Model 1 variance of eps_N (absolute) for a vector of periods P. Fourier form of THEORY_v2 §2.3, written from the
    S3b reviewer's common.py building blocks (cm2, sinc, Delta_N), vectorised over P."""
    P = np.atleast_1d(np.asarray(P, dtype=float))
    m = np.arange(1, M + 1, dtype=float)[:, None]
    D = (w / P)[None, :]
    tau = (Tc / P)[None, :]
    rho = (Tr / P)[None, :]
    return 2 * np.sum(C.cm2(m, D) * C.sinc(m * tau) ** 2 * C.Delta_N(m * rho, N) ** 2, axis=0)


def var_M1_time(w, P, Tc, times):
    """Model 1 variance from the double sum of C_f over arbitrary window start times (exact for uniform phase).
    Independent of the Fourier route: uses Bernoulli-polynomial covariance C_f from common.py."""
    t = np.asarray(times, dtype=float)
    d = t[:, None] - t[None, :]
    return np.mean(C.C_f(d, w, P, Tc))


def weights_by_b(w, P, Tc, bmax, M=4000):
    """W_b = sum_j 2|c_{jb}|^2 sinc^2(jb Tc/P) for b = 1..bmax (THEORY_v2 §4.3)."""
    m = np.arange(1, M + 1, dtype=float)
    D = w / P
    tau = Tc / P
    wm = 2 * C.cm2(m, D) * C.sinc(m * tau) ** 2
    W = np.zeros(bmax + 1)
    for b in range(1, bmax + 1):
        W[b] = wm[b - 1::b].sum()
    return W, wm.sum()


def k_min_def(w, P, Tc, Tr, N, frac=0.25, bfloor=8, bmult=4.0, M=4000):
    """K_min exactly as defined in THEORY_v2 §4.3: over b <= max(bfloor, bmult/rho) with W_b >= frac*sigma1^2/N,
    K_b = N*|b*rho - round(b*rho)|. Returns (K_min, b_at_min, sigma1^2 from the Fourier sum, list of qualifying b)."""
    rho = Tr / P
    bmax = int(max(bfloor, np.ceil(bmult / rho)))
    W, s1sq = weights_by_b(w, P, Tc, bmax, M)
    thr = frac * s1sq / N
    b = np.arange(1, bmax + 1)
    K = N * np.abs(b * rho - np.round(b * rho))
    ok = W[1:] >= thr
    if not ok.any():
        return np.inf, 0, s1sq, []
    i = np.argmin(np.where(ok, K, np.inf))
    return K[i], int(b[i]), s1sq, list(b[ok])


def shortest_interval(x, p=0.95):
    xs = np.sort(x)
    n = len(xs)
    k = int(np.ceil(p * n))
    widths = xs[k - 1:] - xs[:n - k + 1]
    i = int(np.argmin(widths))
    return xs[i], xs[i + k - 1]


def eps_N_mc(rng, w, P, Tc, Tr, N, ndraw, chunk=20000):
    out = []
    left = ndraw
    while left > 0:
        c = min(chunk, left)
        out.append(C.eps_N_sim(rng, w, P, Tc, Tr, N, c))
        left -= c
    return np.concatenate(out)
