import numpy as np
from math import gcd
from common import *
Tc = 68.10; Tr = 2 * Tc
rng = np.random.default_rng(23)

print("== T1b(e) second part: P uniform over interval of length Tr => E RV_n = RV1/n ==")
for w, n in [(34.05, 10), (68.1, 5), (150.0, 20)]:
    Ps = w + 1e-6 + (np.arange(3000) + 0.5) / 3000 * Tr   # P in (w, w+Tr]
    vals = [RV_n_fourier(w, P, Tc, Tr, n, Q=3000) for P in Ps]
    print(f"  w={w} n={n}: mean RV_n over P = {np.mean(vals):.5e}; RV1/n = {RV1_closed_Tr2Tc(w / Tc) / n:.5e}")

print("\n== T1c(b): max_u |e_b| closed form vs direct ==")
worst = 0
for a in range(1, 7):
    for b in range(1, 7):
        if gcd(a, b) != 1: continue
        P = Tr * b / a
        for D in [0.05, 0.1, 0.25, 0.4, 0.7]:
            w = D * P; Pb = P / b; q = np.floor(w / Pb); wb = w - q * Pb
            rb = np.mod(Tc, Pb); Db = wb / Pb
            form = max(min(rb, wb) - rb * Db, rb * Db - max(0, rb + wb - Pb)) / (b * Tc)
            u = np.linspace(0, P, 20001)
            eb = (S_cum(u + Tc, wb, Pb) - S_cum(u, wb, Pb)) / (b * Tc) - (wb / Pb) / b
            worst = max(worst, abs(np.abs(eb).max() - form))
print("  max |direct - formula| = %.2e" % worst)

print("\n== T1c(c) for M1 (N multiple of b): |eps_N|/D <= y/x and <= Tr^2/(4 a^2 Tc w) ==")
worst1 = 0; worst2 = 0
for a in range(1, 7):
    for b in range(1, 7):
        if gcd(a, b) != 1: continue
        P = Tr * b / a
        for D in [0.05, 0.1, 0.25, 0.4, 0.7]:
            w = D * P; x = w / Tc; y = dist_int(x / 2) * 2
            u = np.linspace(0, P, 8001)
            N = 3 * b
            eps = f_win(u[:, None] + np.arange(N)[None, :] * Tr, w, P, Tc).mean(axis=1) - D
            m = np.abs(eps).max() / D
            worst1 = max(worst1, m / (y / x) if y > 1e-12 else m)
            worst2 = max(worst2, m / (Tr ** 2 / (4 * a * a * Tc * w)))
print(f"  max ratio to y/x = {worst1:.4f}; max ratio to Tr^2/(4a^2 Tc w) = {worst2:.4f}  (<=1 => PASS)")

print("\n== T1a(iii) remainder: |eps_N - e_b| <= 2 (s/N) B1 ==")
worst = 0
for a, b in [(1, 2), (1, 3), (2, 3), (3, 4), (1, 5)]:
    P = Tr * b / a
    for D in [0.1, 0.25, 0.4]:
        w = D * P; Pb = P / b; q = np.floor(w / Pb); wb = w - q * Pb
        ap = dist_int(Tc / P) * P; bp = dist_int(w / P) * P; l, h = min(ap, bp), max(ap, bp)
        B1 = l * (1 - h / P) / Tc
        u = np.linspace(0, P, 2001)
        eb = (S_cum(u + Tc, wb, Pb) - S_cum(u, wb, Pb)) / (b * Tc) - (wb / Pb) / b
        for N in [b + 1, 2 * b + 1, 5 * b + 2, 20 * b + b - 1]:
            s = N % b
            eps = f_win(u[:, None] + np.arange(N)[None, :] * Tr, w, P, Tc).mean(axis=1) - D
            worst = max(worst, (np.abs(eps - eb).max()) / (2 * s / N * B1))
print(f"  max |eps_N - e_b| / (2 s B1 / N) = {worst:.4f} (<=1 => PASS)")

print("\n== Boundary limits (§5 table) ==")
for D in [0.05]:
    for w in [5.0, 1.0, 0.2, 0.05]:
        P = w / D
        x = w / Tc
        print(f"  D={D} w={w}: sigma1/D = {sigma1(x, D) / D:.4f}, sqrt(x/(4D^2)) bound (D fixed, w<<Tc) = {x / (4 * D * D):.4f}")
for P in [200.0, 500.0]:
    for w in [5.0, 1.0, 0.1]:
        D = w / P; x = w / Tc
        print(f"  P={P} w={w}: sigma1/D = {sigma1(x, D) / D:.4f}; sqrt(P/Tc - 1) = {np.sqrt(P / Tc - 1):.4f}; sqrtRV1 = {np.sqrt(RV1_closed_Tr2Tc(x)):.4f}; sqrt(Tr/Tc-1)=1")

print("\n== Prop E: discrepancy MC - alpha_edge vs K (claimed O(1/K^2)) ==")
def mwin_alpha(rng, w, P, n, ndraw):
    S = (n - 1) * P + w
    th = rng.uniform(0, Tr, ndraw)
    out = np.empty(ndraw)
    for i in range(ndraw):
        starts = th[i] + Tr * np.arange(int(S / Tr) + 2)
        starts = starts[(starts >= 0) & (starts + Tc <= S)]
        fv = (S_cum(starts + Tc, w, P) - S_cum(starts, w, P)) / Tc
        out[i] = fv.mean() / (n * w / S) - 1
    return out
w = 100.0; D = 0.5; P = w / D
for n in [5, 10, 20, 40, 80]:
    S = (n - 1) * P + w; K = (S - Tc) / Tr
    alpha = -(Tc / (S - Tc)) * (1 / (n * w / S) - 1)
    mc = mwin_alpha(rng, w, P, n, 40000)
    d = mc.mean() - alpha
    print(f"  n={n:>3} K~{K:6.1f}: alpha={alpha:+.5f} MC={mc.mean():+.5f} diff={d:+.2e}  diff*K^2={d * K * K:+.3f}  diff*K={d * K:+.3f}")

print("\n== T1d cascade: boxcar Ts -> comb Tg -> sliding mean Nw -> Nr reads spaced Tread, vs Fourier product (MC) ==")
Ts = 0.1364; Tg = 0.8185; Nw = 32; Nr = 4; Tread = 7.3   # scaled-down toy (ms) to keep MC cheap
for P, D in [(Tg, 0.25), (Tg / 6, 0.25), (2.37, 0.3)]:
    w = D * P
    m = np.arange(1, 20000)
    var_f = 2 * np.sum(cm2(m, D) * sinc(m * Ts / P) ** 2 * Delta_N(m * Tg / P, Nw) ** 2 * Delta_N(m * Tread / P, Nr) ** 2)
    phi = rng.uniform(0, P, 60000)
    # register value at read time t: mean over i<Nw of boxcar over [t - i Tg - Ts, t - i Tg)  (read aligned to slot end; phase uniform anyway)
    acc = np.zeros_like(phi)
    for r in range(Nr):
        t = phi + r * Tread
        reg = np.zeros_like(phi)
        for i in range(Nw):
            reg += f_win(t - i * Tg - Ts, w, P, Ts)
        acc += reg / Nw
    est = acc / Nr - D
    v_mc = est.var(); se = np.sqrt((np.mean((est - est.mean()) ** 4) - v_mc ** 2) / len(est))
    print(f"  P={P:.4f} D={D}: Var_formula={var_f:.4e} Var_MC={v_mc:.4e} z={(v_mc - var_f) / max(se, 1e-30):+.2f}")
