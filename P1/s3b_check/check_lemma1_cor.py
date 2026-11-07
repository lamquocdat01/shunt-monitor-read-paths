"""Lemma 1 (law of overlap), Cor 1.1 (sigma1), Cor 1.2 (bounds), Cor 1.3 (rect vs exact), Lemma 2."""
import numpy as np
from common import *

rng = np.random.default_rng(22)
print("== Lemma 1: E[O], Var O, max|O-EO| vs dense-phase quadrature ==")
worst = dict(E=0, V=0, M=0)
cases = []
# include A<B, A>C/2, A>C (integer turns), l=h, tiny l
for _ in range(400):
    C = 1.0
    A = rng.choice([rng.uniform(0, 1), rng.uniform(0, 3), rng.uniform(0.49, 0.51), 2.0 + rng.uniform(0, 0.05)])
    B = rng.uniform(0.001, 0.999)
    off = (np.arange(2_000_000) + 0.5) / 2_000_000 * C
    O = overlap_arcs(off, A, B, C)
    EO, var, md = lemma1_stats(A, B, C)
    eE = abs(O.mean() - EO)
    eV = abs(O.var() - var)
    eM = abs(np.abs(O - O.mean()).max() - md)
    worst["E"] = max(worst["E"], eE); worst["V"] = max(worst["V"], eV); worst["M"] = max(worst["M"], eM)
    cases.append((A, B, eE, eV, eM))
print("400 random (A,B), C=1, 2e6 midpoint phases: max |err| E=%.2e Var=%.2e maxdev=%.2e" % (worst["E"], worst["V"], worst["M"]))
# explicit boundary cases
for A, B in [(0.5, 0.5), (0.5, 0.1), (0.1, 0.1), (1.0, 0.3), (2.0, 0.3), (0.999, 0.3), (0.001, 0.3), (0.3, 0.999)]:
    off = (np.arange(2_000_000) + 0.5) / 2_000_000
    O = overlap_arcs(off, A, B, 1.0)
    EO, var, md = lemma1_stats(A, B, 1.0)
    print(f"  A={A:<6} B={B:<6} E err={abs(O.mean()-EO):.1e} Var err={abs(O.var()-var):.1e} maxdev err={abs(np.abs(O-O.mean()).max()-md):.1e}")

print("\n== Cor 1.1: sigma1(x,D) vs direct Var f(U) ==")
worst = 0
for _ in range(300):
    D = rng.uniform(0.01, 0.99)
    x = rng.choice([rng.uniform(0.01, 5), rng.uniform(0.01, 0.3), rng.uniform(1.9, 2.1)])
    Tc = 1.0
    w = x * Tc
    P = w / D
    u = (np.arange(1_000_000) + 0.5) / 1_000_000 * P
    fv = f_win(u, w, P, Tc)
    s_direct = fv.std()
    worst = max(worst, abs(s_direct - sigma1(x, D)))
print("300 random (x,D): max |sigma1 direct - closed form| = %.2e" % worst)

print("\n== Cor 1.2 bounds on a 9000-point grid ==")
viol = -1
for x in np.linspace(0.01, 6, 100):
    for D in np.linspace(0.005, 0.995, 90):
        s = sigma1(x, D)
        Tc = 1.0; w = x; P = w / D; a = min(w, P - w)
        bnd = min(np.sqrt(D * (1 - D)), a / (2 * Tc), P / (np.sqrt(48) * Tc))
        viol = max(viol, s - bnd)
print("max (sigma1 - bound) = %.2e  (negative => no violation)" % viol)

print("\n== Cor 1.3: ratio sigma_exact / (B1/sqrt3) over grid ==")
ratios = []
for x in np.linspace(0.01, 6, 200):
    for D in np.linspace(0.005, 0.995, 100):
        Tc = 1.0; w = x; P = w / D
        ap = dist_int(Tc / P) * P; bp = dist_int(w / P) * P
        l, h = min(ap, bp), max(ap, bp)
        B1 = l * (1 - h / P) / Tc
        s = sigma1(x, D)
        if B1 > 1e-12:
            ratios.append(s / (B1 / np.sqrt(3)))
ratios = np.array(ratios)
print("sigma/u_rect: max = %.3f (authors: 1.73 under-estimate), MIN = %.4f (rect OVER-estimates by %.0fx)" % (ratios.max(), ratios.min(), 1 / ratios.min()))

print("\n== Lemma 2: R_s Bernoulli form vs direct; F2''=R_s; C_f vs MC; double-integral identity ==")
worst = 0
for _ in range(50):
    w = rng.uniform(0.05, 0.95); P = 1.0; u = rng.uniform(-3, 3)
    worst = max(worst, abs(R_s(u, w, P) - R_s_direct(u, w, P)))
print("R_s: max |Bernoulli - direct| = %.2e" % worst)
# F2'' = R_s by finite difference
worst = 0
for _ in range(50):
    w = rng.uniform(0.05, 0.95); P = 1.3; u = rng.uniform(-3, 3); hh = 1e-4
    d2 = (F2(u + hh, w, P) - 2 * F2(u, w, P) + F2(u - hh, w, P)) / hh ** 2
    worst = max(worst, abs(d2 - R_s(u, w, P)))
print("F2'': max |finite diff - R_s| = %.2e (h=1e-4, kinks of R_s limit this)" % worst)
# C_f vs MC
worst = 0
for _ in range(30):
    w = rng.uniform(0.05, 0.95); P = 1.0; Tc = rng.uniform(0.05, 2.5); Dl = rng.uniform(-2, 2)
    u = (np.arange(400_000) + 0.5) / 400_000 * P
    f0 = f_win(u, w, P, Tc); f1 = f_win(u + Dl, w, P, Tc)
    cov = np.mean(f0 * f1) - f0.mean() * f1.mean()
    worst = max(worst, abs(cov - C_f(Dl, w, P, Tc)))
print("C_f(Delta): max |quadrature - formula| = %.2e" % worst)
# double integral identity
worst = 0
for _ in range(20):
    w = rng.uniform(0.05, 0.95); P = 1.0
    a, b = rng.uniform(-2, 2, 2); A, B = rng.uniform(0.1, 3, 2)
    nx = 1500
    xs = a + (np.arange(nx) + 0.5) * A / nx
    ys = b + (np.arange(nx) + 0.5) * B / nx
    val = R_s(xs[:, None] - ys[None, :], w, P).sum() * (A / nx) * (B / nx)
    form = F2(a + A - b, w, P) - F2(a - b, w, P) - F2(a + A - b - B, w, P) + F2(a - b - B, w, P)
    worst = max(worst, abs(val - form))
print("double-integral identity: max |midpoint quadrature - formula| = %.2e (quadrature error ~1e-5)" % worst)
