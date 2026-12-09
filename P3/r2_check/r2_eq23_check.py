#!/usr/bin/env python3
"""R2 independent check of Eq.(2) and Eq.(3), Topic 22. Written from the PDF only
(no author code read). Units: Tr = 1. Usage: python3 r2_eq23_check.py --seed 22
"""
import argparse, json, numpy as np

def G(t, P, w, n):
    """cumulative integral of unit-height n-pulse train (pulses [jP, jP+w))"""
    j = np.floor(t / P)
    full = np.clip(j, 0, n) * w
    part = np.where((j >= 0) & (j < n), np.minimum(t - j * P, w), 0.0)
    return full + part

def alpha_sim(theta, kappa, P, w, n):
    """direct time-domain alpha(theta) for boxcar windows [theta+k, theta+k+kappa), Tr=1"""
    end = (n - 1) * P + w
    k = np.arange(-2, int(np.ceil(end)) + 2)
    s = theta[:, None] + k[None, :]
    q = (G(s + kappa, P, w, n) - G(s, P, w, n)).sum(axis=1) / kappa
    return q / (n * w) - 1.0

def alpha_inst(theta, P, w, n):
    """instantaneous sampler (kappa -> 0)"""
    end = (n - 1) * P + w
    k = np.arange(-2, int(np.ceil(end)) + 2)
    s = theta[:, None] + k[None, :]
    j = np.floor(s / P)
    g = ((j >= 0) & (j < n) & (s - j * P < w)).astype(float)
    return g.sum(axis=1) / (n * w) - 1.0

def sinc(x):
    return np.sinc(x)  # sin(pi x)/(pi x)

def dirichlet(y, n):
    # reduce y mod 1 first: at exact resonances (y integer) the naive ratio is 0/0 rounding noise
    f = y - np.round(y)
    num, den = np.sin(np.pi * n * f), n * np.sin(np.pi * f)
    out = np.ones_like(y)          # limit |Delta_n| = 1 at integer y (sign irrelevant, squared)
    ok = np.abs(f) > 1e-9
    out[ok] = num[ok] / den[ok]
    return out

def var_eq2(kappa, P, w, n, Q=200000):
    q = np.arange(1, Q + 1, dtype=float)
    return 2.0 * np.sum(sinc(q * kappa) ** 2 * sinc(q * w) ** 2 * dirichlet(q * P, n) ** 2)

def geom(a, b, K, n, sign):
    return (b + sign * K / n) / a      # P/Tr such that K = N|b*rho - a|

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--M", type=int, default=20000); args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    out = {"seed": args.seed, "eq2": [], "eq3": {}, "notes": []}
    M = args.M
    th_grid = (np.arange(M) + 0.5) / M
    Ks = [0, 0, 0.25, 0.5, 0.5, 1, 1, 1.5, 2, 3, 5, 8.4, 13.7, 20]
    pts = []
    for i in range(28):
        a, b = [(1, 1), (1, 2), (2, 1), (2, 3), (3, 2), (1, 3)][i % 6]
        K = Ks[i % len(Ks)]
        n = int(rng.choice([5, 10, 20, 40, 80]))
        if K >= n / 2: n = int(4 * K) + 5
        kappa = float(rng.choice([0.07, 0.13, 0.2, 0.35, 0.43, 0.5, 0.7, 0.9, 0.9987]))
        P = geom(a, b, K, n, int(rng.choice([-1, 1])))
        w = float(rng.uniform(0.1, 0.9)) * P
        pts.append((a, b, K, n, kappa, P, w))
    worst = 0.0
    for (a, b, K, n, kappa, P, w) in pts:
        v_quad = alpha_sim(th_grid, kappa, P, w, n); m_quad = float(v_quad.mean()); v_quad = float(v_quad.var())
        th_mc = rng.uniform(0, 1, 20000)
        v_mc = float(alpha_sim(th_mc, kappa, P, w, n).var())
        v_ser = float(var_eq2(kappa, P, w, n))
        rel = abs(v_ser - v_quad) / max(v_quad, 1e-300)
        if rel > 1e-5 and v_quad > 1e-20:   # refine theta quadrature (alpha is piecewise linear with many kinks)
            Mr = 800000; acc = []
            for c in range(40):
                th = (np.arange(c * Mr // 40, (c + 1) * Mr // 40) + 0.5) / Mr
                acc.append(alpha_sim(th, kappa, P, w, n))
            v_quad = float(np.concatenate(acc).var()); rel = abs(v_ser - v_quad) / v_quad
        if v_quad <= 1e-20: rel = 0.0 if v_ser < 1e-12 else 1.0   # exact Fejer zero: absolute criterion
        worst = max(worst, rel)
        out["eq2"].append(dict(a=a, b=b, K=K, n=n, kappa=kappa, P_over_Tr=P, w_over_Tr=w,
                               mean_alpha=m_quad, var_series=v_ser, var_quadrature=v_quad,
                               var_mc20000=v_mc, rel_err_series_vs_quad=rel,
                               sd=float(np.sqrt(v_quad))))
    out["eq2_worst_rel_err"] = worst
    out["eq2_pass"] = bool(worst < 1e-3)
    Mi = 20000; thi = (np.arange(Mi) + 0.5) / Mi
    viol = 0; maxr = 0.0; rows = []; n_trials = 600
    for t in range(n_trials):
        a, b = [(1, 1), (1, 2), (2, 1), (2, 3), (3, 2), (1, 3), (3, 1)][t % 7]
        n = int(rng.integers(2, 40))
        K = float(rng.choice([0, 0, 0.5, 1, 2])) if t % 2 == 0 else float(rng.uniform(0, n / 2))
        P = geom(a, b, K, n, int(rng.choice([-1, 1])))
        if P <= 0.05: continue
        w = float(rng.uniform(0.02, 0.98)) * P
        kappa = float(rng.uniform(0.02, 0.9995))
        sd_k = np.sqrt(alpha_sim(th_grid[::4], kappa, P, w, n).var())
        sd_0 = np.sqrt(alpha_inst(thi, P, w, n).var())
        bound = (1 - kappa) / kappa
        r = sd_k / (bound * sd_0) if sd_0 > 0 else 0.0
        r_triv = sd_k / sd_0 if sd_0 > 0 else 0.0
        if r > 1 + 2e-3: viol += 1
        maxr = max(maxr, r)
        rows.append((kappa, K, n, w / P, P, sd_k, sd_0, bound, r, r_triv))
    rows = np.array(rows)
    out["eq3"]["trials"] = int(len(rows)); out["eq3"]["violations"] = int(viol)
    out["eq3"]["max_SDk_over_bound"] = float(maxr)
    for lo, hi in [(0.02, 0.2), (0.2, 0.5), (0.5, 0.8), (0.8, 0.95), (0.95, 0.9995)]:
        s = rows[(rows[:, 0] >= lo) & (rows[:, 0] < hi)]
        out["eq3"]["kappa[%g,%g)" % (lo, hi)] = dict(n=int(len(s)), bound_min=float(s[:, 7].min()), bound_max=float(s[:, 7].max()),
            max_SDk_over_SD0=float(s[:, 9].max()), median_SDk_over_SD0=float(np.median(s[:, 9])),
            max_tightness=float(s[:, 8].max()), median_tightness=float(np.median(s[:, 8])))
    out["eq3"]["trivial_bound_SDk_le_SD0_violations"] = int((rows[:, 9] > 1 + 2e-3).sum())
    out["eq3_pass"] = bool(viol == 0)
    k1 = {}
    for name, kap in [("0x3FEF_L", 0.2001), ("0x3FFF_L", 0.5), ("0x387F_L", 0.9987)]:
        n = 20; P = 1.0; w = 0.7
        k1[name] = dict(sd_alias=float(np.sqrt(alpha_sim(th_grid, kap, P, w, n).var())),
                        sd0=float(np.sqrt(alpha_inst(thi, P, w, n).var())), bound_factor=(1 - kap) / kap)
    out["k1_like_locked_w0.7_rho1"] = k1
    uni = []
    for K in [0, 0.5, 1, 2, 8.4]:
        for (a, b, n, wf) in [(1, 1, 20, 0.7), (1, 1, 20, 0.3), (1, 2, 20, 0.7), (2, 1, 20, 0.35), (1, 1, 80, 0.7)]:
            P = geom(a, b, K, n, 1); w = wf * P
            uni.append(dict(K=K, a=a, b=b, n=n, w_over_P=wf, sd=float(np.sqrt(alpha_sim(th_grid, 0.5, P, w, n).var()))))
    out["sd_at_fixed_K_kappa0.5"] = uni
    json.dump(out, open("r2_eq23_output.json", "w"), indent=1)
    print("Eq2 worst rel err (series vs quadrature):", worst, "PASS" if out["eq2_pass"] else "FAIL")
    for r in out["eq2"]:
        print("  a/b=%d/%d K=%5.2f n=%3d kap=%.4f w/Tr=%.3f  SD=%.5f  ser/quad-1=%+.1e  mc/quad-1=%+.1e mean=%+.1e" % (
            r["a"], r["b"], r["K"], r["n"], r["kappa"], r["w_over_Tr"], r["sd"],
            r["var_series"] / r["var_quadrature"] - 1, r["var_mc20000"] / r["var_quadrature"] - 1, r["mean_alpha"]))
    print("Eq3:", json.dumps(out["eq3"], indent=1))
    print("K1-like:", json.dumps(k1, indent=1))
    for u in uni: print("  fixedK", u)
