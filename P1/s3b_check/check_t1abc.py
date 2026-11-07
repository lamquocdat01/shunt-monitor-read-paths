"""T1a (bias conditions), T1b (variance forms, table values, detuning average), T1c (bounds), Prop E, delta_VI, 6.3 prediction."""
import numpy as np
from math import gcd
from common import *

Tc = 68.10
Tr = 2 * Tc
rng = np.random.default_rng(22)

print("== T1a(i): uniform phase => E[eps_N]=0, E[r_n]=0 (MC, seed 22) ==")
worst_z = 0
for w, D, N, n in [(34.05, 0.25, 16, 1), (68.1, 0.25, 440, 10), (0.5, 0.05, 440, 10), (204.3, 0.25, 16, 3), (13.62, 0.1, 440, 1)]:
    P = w / D
    e = eps_N_sim(rng, w, P, Tc, Tr, N, 200000)
    r = r_n_sim(rng, w, P, Tc, Tr, n, 200000)
    for name, v in [("M1", e), ("M3", r)]:
        se = v.std() / np.sqrt(len(v))
        z = v.mean() / se if se > 0 else 0
        worst_z = max(worst_z, abs(z))
print("  max |z| of mean over 10 cells = %.2f" % worst_z)

print("\n== T1a(iii)/(iv): commensurate rho=a/b, N=b: eps_N(u) vs e_b(u); zero iff bD in Z or b*Tc/P in Z ==")
viol = 0
checked = 0
for a in range(1, 8):
    for b in range(1, 8):
        if gcd(a, b) != 1:
            continue
        P = Tr * b / a
        for D in [0.05, 0.1, 0.25, 0.5, 0.75, 1 / 3, 2 / 7]:
            w = D * P
            if w >= P: continue
            Pb = P / b
            q = np.floor(w / Pb); wb = w - q * Pb
            u = np.linspace(0, P, 4001)
            # eps_N with N=b, fixed phases
            k = np.arange(b)
            epsN = f_win(u[:, None] + k[None, :] * Tr, w, P, Tc).mean(axis=1) - D
            eb = (S_cum(u + Tc, wb, Pb) - S_cum(u, wb, Pb)) / (b * Tc) - (wb / Pb) / b
            viol = max(viol, np.abs(epsN - eb).max())
            zero_pred = (abs(b * D - round(b * D)) < 1e-9) or (abs(b * Tc / P - round(b * Tc / P)) < 1e-9)
            zero_obs = np.abs(epsN).max() < 1e-9
            checked += 1
            if zero_pred != zero_obs:
                print(f"  MISMATCH a={a} b={b} D={D:.4f}: pred zero={zero_pred} obs max|eps|={np.abs(epsN).max():.3e}")
print(f"  {checked} (a,b,D) cases: max |eps_N - e_b| = {viol:.2e}; iff-condition mismatches printed above (none => PASS)")
# Tr=2Tc: second condition <=> a even
print("  check 'a even' <=> b*Tc/P in Z for Tr=2Tc:", all(((a % 2 == 0) == (abs(b * Tc / (Tr * b / a) - round(b * Tc / (Tr * b / a))) < 1e-9)) for a in range(1, 20) for b in range(1, 20) if gcd(a, b) == 1))

print("\n== T1a(ii): Koksma-type bound with golden ratio rho ==")
rho = (1 + 5 ** 0.5) / 2
P = Tr / rho; D = 0.25; w = D * P
for N in [10, 100, 1000, 10000, 100000]:
    e = f_win(0.123 * P + np.arange(N) * Tr, w, P, Tc).mean() - D
    print(f"  N={N:>6}: N*|eps_N| = {N * abs(e):.3f}")

print("\n== T1b(b): Fourier series vs MC (seed 22, 100k phases) ==")
cells = [(34.05, 0.25, 440), (68.1, 0.25, 16), (13.62, 0.1, 440), (204.3, 0.25, 440), (300.0, 0.1, 440), (0.5, 0.05, 440), (68.1, 0.25, 441), (100.0, 0.3, 441)]
for w, D, N in cells:
    P = w / D
    e = eps_N_sim(rng, w, P, Tc, Tr, N, 100000)
    v_mc = e.var(); v_f = var_eps_N_fourier(w, P, Tc, Tr, N)
    # SE of variance estimate
    se = np.sqrt((np.mean((e - e.mean()) ** 4) - v_mc ** 2) / len(e))
    z = (v_mc - v_f) / se if se > 0 else 0
    print(f"  w={w:>6} D={D:<5} N={N}: Var_F={v_f:.6e} Var_MC={v_mc:.6e} z={z:+.2f}")

print("\n== T1b(c): RV_n Fourier vs MC; RV1 closed form (Tr=2Tc) ==")
for w, D, n in [(68.1, 0.05, 10), (204.3, 0.25, 10), (34.05, 0.25, 1), (13.62, 0.1, 1), (100.0, 0.3, 7), (300.0, 0.1, 3)]:
    P = w / D
    r = r_n_sim(rng, w, P, Tc, Tr, n, 100000)
    v_mc = r.var(); v_f = RV_n_fourier(w, P, Tc, Tr, n)
    se = np.sqrt((np.mean((r - r.mean()) ** 4) - v_mc ** 2) / len(r))
    extra = f" RV1_closed={RV1_closed_Tr2Tc(w / Tc):.6e}" if n == 1 else ""
    print(f"  w={w:>6} D={D:<5} n={n:>2}: RV_F={v_f:.6e} RV_MC={v_mc:.6e} z={(v_mc - v_f) / se:+.2f}{extra}")
# closed-form vs Fourier n=1 on a grid
worst = 0
for x in np.linspace(0.02, 6, 300):
    worst = max(worst, abs(RV_n_fourier(x * Tc, 10 * x * Tc, Tc, Tr, 1) - RV1_closed_Tr2Tc(x)))
print("  RV1: max |Fourier(Q=2e4) - closed| over 300 x = %.2e" % worst)

print("\n== Table §4 (N=441) recomputation ==")
print("  x     D     rho    sigma1/D   sqrt(Var eps_441)/D   sqrtRV1   R=y/x")
for x, D in [(0.5, .25), (1, .25), (1, .1), (1, .05), (0.2, .1), (1.5, .25), (2, .25), (3, .25), (0.05, .25)]:
    w = x * Tc; P = w / D
    v = var_eps_N_fourier(w, P, Tc, Tr, 441)
    y = dist_int(x / 2) * 2
    print(f"  {x:<5} {D:<5} {Tr / P:<6.3f} {sigma1(x, D) / D:<10.4f} {np.sqrt(v) / D:<20.4f} {np.sqrt(RV1_closed_Tr2Tc(x)):<9.4f} {y / x:.4f}")

print("\n== T1b(e): detuning average  E_rho[Var eps_N] = sigma1^2/N ? ==")
for w, D, N in [(34.05, 0.25, 441), (68.1, 0.25, 16), (300.0, 0.1, 441)]:
    P = w / D
    rhos = (np.arange(4000) + 0.5) / 4000 + 0.3   # rho uniform over interval length 1
    vals = [var_eps_N_fourier(w, P, Tc, rho * P, N, M=4000) for rho in rhos]
    print(f"  w={w} D={D} N={N}: mean Var over rho in [0.3,1.3] = {np.mean(vals):.4e}; sigma1^2/N = {(sigma1(w / Tc, D)) ** 2 / N:.4e}  (note: Tr ranges {0.3 * P:.0f}..{1.3 * P:.0f} ms vs Tc=68.1 -> windows overlap for Tr<Tc)")

print("\n== Detuning sensitivity near lock (x=0.5, D=0.25, rho=1, N=441): Var/D^2 vs beats K = N*(rho-1) ==")
w = 34.05; D = 0.25; P = w / D; N = 441
s2 = sigma1(0.5, 0.25) ** 2 / D ** 2
print(f"  locked SD/D = {np.sqrt(s2):.4f}; detuning-average SD/D = sigma1/(D sqrtN) = {np.sqrt(s2 / N):.4f}")
for K in [0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 20.0]:
    rho = 1 + K / N
    v = var_eps_N_fourier(w, P, Tc, rho * P, N)
    print(f"  K={K:>5} beats (P change {100 * (1 / rho - 1):+.3f}%): SD/D = {np.sqrt(v) / D:.5f}   ratio locked/this = {np.sqrt(s2 / (v / D ** 2)):.1f}")
print("  Author §6.3 claims ratio 680 at '~0.2 % detuning'. Ratio at K=1 vs K=0.5 differ by ~2 orders of magnitude.")
# also M2 (eps_E) includes zeta: at exact K=1 beat, zeta != 0
print("  (M2 note) zeta variance at K=1: Var O(N Tr, w; P)/(N Tr)^2 /D^2 =", end=" ")
rho = 1 + 1 / N
_, vz, _ = lemma1_stats(N * rho * P, w, P)
print(f"{np.sqrt(vz) / (N * rho * P) / D:.5f} (SD/D) -- same order as the M1 'detuned' value, so the 680x applies to M1 not to E-hat - E")

print("\n== T1c(c): |r_n| <= y/x (Tr=2Tc) over phases, periodic AND irregular trains ==")
worst_ratio = 0
for _ in range(300):
    x = rng.uniform(0.05, 6); w = x * Tc
    n = rng.integers(1, 8)
    gaps = rng.uniform(w, 5 * w, n)  # irregular spacing >= w
    starts = np.concatenate([[0], np.cumsum(gaps)[:-1]])
    theta = np.linspace(0, Tr, 20001)
    O = np.zeros_like(theta)
    for a in starts:
        O += S_cum(a + w - theta, Tc, Tr) - S_cum(a - theta, Tc, Tr)
    r = (Tr / Tc) * O / (n * w) - 1
    y = dist_int(x / 2) * 2
    worst_ratio = max(worst_ratio, np.abs(r).max() / (y / x) if y > 1e-12 else np.abs(r).max())
print("  max over 300 random trains of max_phase|r_n| / (y/x) = %.6f (<=1 => bound holds; =1 => tight)" % worst_ratio)
# tightness at n=1
x = 3.0; w = x * Tc
theta = np.linspace(0, Tr, 200001)
r = (Tr / Tc) * (S_cum(w - theta, Tc, Tr) - S_cum(-theta, Tc, Tr)) / w - 1
print(f"  n=1, x=3: max|r| = {np.abs(r).max():.5f} vs y/x = {1 / 3:.5f}")

print("\n== Prop E (MWIN edge bias) vs MC ==")
def mwin_alpha(rng, w, P, n, ndraw):
    S = (n - 1) * P + w
    th = rng.uniform(0, Tr, ndraw)
    out = np.empty(ndraw)
    for i in range(ndraw):
        starts = th[i] + Tr * np.arange(int(S / Tr) + 2)
        starts = starts[(starts >= 0) & (starts + Tc <= S)]
        if len(starts) == 0:
            out[i] = np.nan; continue
        # f over finite train: S_cum on periodic train is exact inside [0,S] since windows inside train
        fv = (S_cum(starts + Tc, w, P) - S_cum(starts, w, P)) / Tc
        out[i] = fv.mean() / (n * w / S) - 1
    return out
for w, D, n in [(68.1, 0.05, 44), (204.3, 0.25, 73), (100.0, 0.5, 10), (30.0, 0.25, 500)]:
    P = w / D; S = (n - 1) * P + w
    if w >= Tc:
        A = Tc / 2
    else:
        A = w * (1 - w / (2 * Tc))  # pulse [0,w) within [0,Tc): int_0^w (1 - t/Tc) dt
    alpha = (S / (n * w)) * (n * w - 2 * A) / (S - Tc) - 1
    mc = mwin_alpha(rng, w, P, n, 20000)
    se = np.nanstd(mc) / np.sqrt(np.sum(~np.isnan(mc)))
    print(f"  w={w} D={D} n={n} S={S / 1000:.2f}s: alpha_edge={alpha:+.5f} MC={np.nanmean(mc):+.5f} z={(np.nanmean(mc) - alpha) / se:+.2f}")

print("\n== delta_VI formula vs MC (dV/Von = 2%) ==")
for w, D in [(0.5, 0.25), (204.3, 0.25), (68.1, 0.1)]:
    P = w / D; dV = 0.02; Von = 1.0; Voff = Von + dV; Ion = 1.0
    u = rng.uniform(0, P, 400000)
    fI = f_win(u, w, P, Tc); fV = f_win(u + Tc, w, P, Tc)
    Vhat = Voff - dV * fV; Ihat = Ion * fI
    mc = np.mean(Vhat * Ihat) / (D * Von * Ion) - 1
    form = (dV / Von) * ((1 - D) - C_f(Tc, w, P, Tc) / D)
    print(f"  w={w} D={D}: formula={form:+.5f} MC={mc:+.5f}")
