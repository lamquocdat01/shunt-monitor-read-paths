"""Independent re-implementation of the boxcar monitor on a rectangular pulse train.
Nothing here is copied from the authors' code; only the problem statement is used.
"""
import numpy as np


def S_cum(t, w, P):
    """Cumulative integral of s(t) (1 on [0,w) mod P) from 0 to t, t>=0 or any real."""
    t = np.asarray(t, dtype=float)
    k = np.floor(t / P)
    r = t - k * P
    return k * w + np.minimum(r, w)


def f_win(u, w, P, Tc):
    """Boxcar average of s over [u, u+Tc)."""
    return (S_cum(u + Tc, w, P) - S_cum(u, w, P)) / Tc


def overlap_arcs(offset, A, B, C):
    """Length of intersection of arc [0,A) and arc [offset, offset+B) on circle C.
    Exact, handles A,B larger than C (counts multiplicity)."""
    # intersection length of [0,A) with [o, o+B) on the real line, then wrapped:
    # use cumulative counting: amount of [o,o+B) that lies in the set {t: t mod C in [0, A mod C)} plus floor turns
    qa, ra = np.divmod(A, C)
    # arc A covers each point qa times plus the arc [0,ra)
    # overlap with arc B: qa*B + overlap(ra arc, B arc)
    # overlap of [o,o+B) with periodic set [0,ra) mod C  = S_cum(o+B; ra, C) - S_cum(o; ra, C)
    return qa * B + (S_cum(offset + B, ra, C) - S_cum(offset, ra, C))


def dist_int(x):
    return np.abs(x - np.round(x))


def lemma1_stats(A, B, C):
    ap = dist_int(A / C) * C
    bp = dist_int(B / C) * C
    l, h = min(ap, bp), max(ap, bp)
    EO = A * B / C
    var = l ** 2 * (h / C - l / (3 * C) - h ** 2 / C ** 2)
    maxdev = l * (1 - h / C)
    return EO, var, maxdev


def sigma1(x, D):
    """Corollary 1.1 closed form, dimensionless."""
    rt = dist_int(D / x)
    at = min(D, 1 - D)
    L, H = min(rt, at), max(rt, at)
    return (x / D) * L * np.sqrt(H * (1 - H) - L / 3)


def B2(X):
    X = np.mod(X, 1.0)
    return X ** 2 - X + 1 / 6


def B4(X):
    X = np.mod(X, 1.0)
    return X ** 4 - 2 * X ** 3 + X ** 2 - 1 / 30


def R_s(u, w, P):
    D = w / P
    X = u / P
    return B2(X) - 0.5 * B2(X + D) - 0.5 * B2(X - D)


def F2(u, w, P):
    D = w / P
    X = u / P
    return (P ** 2 / 12) * (B4(X) - 0.5 * B4(X + D) - 0.5 * B4(X - D))


def C_f(Delta, w, P, Tc):
    return (F2(Delta + Tc, w, P) + F2(Delta - Tc, w, P) - 2 * F2(Delta, w, P)) / Tc ** 2


def R_s_direct(u, w, P, n=200000):
    """Direct autocovariance by quadrature on a fine grid."""
    t = (np.arange(n) + 0.5) * P / n
    s = (np.mod(t, P) < w).astype(float)
    s2 = (np.mod(t + u, P) < w).astype(float)
    return np.mean(s * s2) - (w / P) ** 2


def sinc(x):
    return np.sinc(x)  # numpy sinc = sin(pi x)/(pi x)


def cm2(m, D):
    return (1 - np.cos(2 * np.pi * m * D)) / (2 * np.pi ** 2 * m ** 2)


def Delta_N(y, N):
    y = np.asarray(y, dtype=float)
    s = np.sin(np.pi * y)
    out = np.empty_like(y)
    small = np.abs(s) < 1e-12
    out[~small] = np.sin(np.pi * N * y[~small]) / (N * s[~small])
    out[small] = 1.0  # +-1, squared anyway
    return out


def var_eps_N_fourier(w, P, Tc, Tr, N, M=20000):
    m = np.arange(1, M + 1)
    D = w / P
    tau = Tc / P
    rho = Tr / P
    return 2 * np.sum(cm2(m, D) * sinc(m * tau) ** 2 * Delta_N(m * rho, N) ** 2)


def RV_n_fourier(w, P, Tc, Tr, n, Q=20000):
    q = np.arange(1, Q + 1)
    eta = Tc / Tr
    return 2 * np.sum(sinc(q * eta) ** 2 * sinc(q * w / Tr) ** 2 * Delta_N(q * P / Tr, n) ** 2)


def RV1_closed_Tr2Tc(x):
    y = dist_int(x / 2) * 2
    return (y / x) ** 2 * (1 - 2 * y / 3)


def eps_N_sim(rng, w, P, Tc, Tr, N, ndraw, fixed_t0=None):
    """M1 error for ndraw uniform phases (phase of pulse train uniform on [0,P))."""
    phi = rng.uniform(0, P, ndraw) if fixed_t0 is None else np.full(ndraw, fixed_t0)
    k = np.arange(N)
    u = phi[:, None] + k[None, :] * Tr
    return f_win(u, w, P, Tc).mean(axis=1) - w / P


def r_n_sim(rng, w, P, Tc, Tr, n, ndraw):
    """M3: finite train of n pulses at [jP, jP+w), comb phase uniform on [0,Tr); all windows counted.
    O = sum over pulses of overlap with the comb. Comb = union of [theta + kTr, theta+kTr+Tc)."""
    theta = rng.uniform(0, Tr, ndraw)
    O = np.zeros(ndraw)
    for j in range(n):
        a = j * P
        # overlap of [a, a+w) with periodic comb (period Tr, on-length Tc, phase theta):
        # = S_cum(a + w - theta; Tc, Tr) - S_cum(a - theta; Tc, Tr)
        O += S_cum(a + w - theta, Tc, Tr) - S_cum(a - theta, Tc, Tr)
    return (Tr / Tc) * O / (n * w) - 1
