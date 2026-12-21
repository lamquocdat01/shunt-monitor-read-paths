#!/usr/bin/env python3
"""R2 round 2, topic 22 -- independent re-derivation check of the K2 variance formula.

Written from the manuscript text only (Eq. (5), Sec. 5.7, Table 7); no author code read.

Derivation (reviewer's own):
  g(t)  = unit-height train of n rectangular pulses (width w, period P), starting at t=0.
  y(t)  = (g*h)(t), h(t) = exp(-t/tau)/tau for t>=0   (one-pole filter, DC gain 1).
  log   : ticks t_k = k*T - theta, theta ~ U[0,T);  Q_hat = T * sum_k y(t_k)  (all ticks, incl. tail).
  ref   : integral of y over all time = n*w.          alpha = Q_hat/(n*w) - 1.
  Poisson summation: T*sum_k y(kT-theta) = sum_q Y(q/T) e^{-2 pi i q theta/T}, Y = G*H,
  |H(f)|^2 = 1/(1+(2 pi f tau)^2), |G(q/T)| = n w |sinc(qw/T)| |Delta_n(qP/T)|
  => E[alpha]=0, Var_theta(alpha) = 2 sum_{q>=1} sinc^2(qw/T) Delta_n^2(qP/T) / (1+(2 pi q tau/T)^2).
  This is Eq. (5) of the manuscript.

Part A: formula vs time-domain simulation (exact filter response, instantaneous sampling)
        on >= 12 points, locked (P = m*T) and unlocked.  PASS if max rel. dev < 1e-3 (grid)
        and MC within 4 sigma.
Part B: sampling distribution of the SD of 30 runs in the two locked log cells
        (do 34.2 % and 27.7 % agree with one common prediction?).
Part C: pulse-shape sensitivity of the cell with the spectral null (log, unlocked, w/P=0.5).
Part D: floor-only null model applied to the numbers printed in Table 7.
Part E: HYPOTHETICAL discrete chain (conversion of length Tc_in every T_round, recursive
        average with coefficient a, register read by 'latest value' log). Reviewer's own
        sensitivity model, not the author's; shows whether a continuous one-pole filter is
        distinguishable from a discrete recursive average on this grid.
"""
import argparse, json, math, sys
import numpy as np

def sinc(x):
    return np.sinc(x)  # sin(pi x)/(pi x)

def dirichlet2(n, y):
    y = np.asarray(y, float)
    d = y - np.round(y)
    s = np.sin(np.pi * d)
    out = np.ones_like(d)
    m = np.abs(s) > 1e-12
    out[m] = (np.sin(np.pi * n * d[m]) / (n * s[m])) ** 2
    return out

def var_formula(T, tau, P, w, n, qmax=200000, shape=None):
    q = np.arange(1, qmax + 1, dtype=float)
    H2 = 1.0 / (1.0 + (2 * np.pi * q * tau / T) ** 2)
    if shape is None:
        S2 = sinc(q * w / T) ** 2
    else:
        S2 = shape(q / T) ** 2
    return float(2 * np.sum(H2 * S2 * dirichlet2(n, q * P / T)))

def y_train(t, tau, P, w, n):
    """Exact one-pole response to n unit pulses starting at 0, evaluated at times t (any shape)."""
    t = np.asarray(t, float)[..., None]
    s = (np.arange(n) * P)[None, :] if t.ndim == 2 else np.arange(n) * P
    u = t - s
    on = (u >= 0) & (u < w)
    after = u >= w
    r = np.zeros_like(u)
    r[on] = 1.0 - np.exp(-u[on] / tau)
    r[after] = np.expm1(w / tau) * np.exp(-u[after] / tau)
    return r.sum(axis=-1)

def alpha_sim(theta, T, tau, P, w, n):
    """alpha for an array of phases theta in [0,T)."""
    tend = n * P + 40 * tau
    k = np.arange(0, int(math.ceil(tend / T)) + 2)
    out = np.empty(len(theta))
    step = 200
    for i in range(0, len(theta), step):
        th = theta[i:i + step]
        t = k[None, :] * T - th[:, None]
        y = y_train(t.reshape(-1), tau, P, w, n).reshape(t.shape)
        out[i:i + step] = T * y.sum(axis=1) / (n * w) - 1.0
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=22)
    ap.add_argument("--grid", type=int, default=1500)
    ap.add_argument("--mc", type=int, default=3000)
    ap.add_argument("--out", default="r2b_k2_output.json")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    TL, TC, TAU = 1.0010, 0.4191, 0.445
    # (label, T, tau, P, w, n)
    pts = [
        ("K2 log locked .25 (P=2T)",  TL, TAU, 2 * TL, 0.5 * TL, 30),
        ("K2 log locked .50 (P=T)",   TL, TAU, TL, 0.5 * TL, 60),
        ("K2 log unlocked .25",       TL, TAU, 1.767, 0.25 * 1.767, 34),
        ("K2 log unlocked .50",       TL, TAU, 0.801, 0.5 * 0.801, 75),
        ("K2 CVRF locked .25",        TC, TAU, 2 * TL, 0.5 * TL, 30),
        ("K2 CVRF locked .50",        TC, TAU, TL, 0.5 * TL, 60),
        ("K2 CVRF unlocked .25",      TC, TAU, 1.767, 0.25 * 1.767, 34),
        ("K2 CVRF unlocked .50",      TC, TAU, 0.801, 0.5 * 0.801, 75),
        ("locked P=3T w/P=.2",        TL, TAU, 3 * TL, 0.6 * TL, 20),
        ("locked P=T w/P=.1",         TL, TAU, TL, 0.1 * TL, 40),
        ("locked P=T/2... (2 pulses per tick) w/P=.3", TL, TAU, TL / 2, 0.15 * TL, 80),
        ("near lock P=T(1+1/200)",    TL, TAU, TL * 1.005, 0.3 * TL, 50),
        ("half beat P=T(1+1/(2n))",   TL, TAU, TL * (1 + 1 / 80), 0.4 * TL, 40),
        ("unlocked P=0.731 w/P=.37",  TL, TAU, 0.731, 0.37 * 0.731, 61),
        ("unlocked P=1.337 tau=0.1",  TL, 0.100, 1.337, 0.21 * 1.337, 45),
        ("locked P=T tau=0.05",       TL, 0.050, TL, 0.25 * TL, 30),
        ("locked P=2T tau=2.0",       TL, 2.000, 2 * TL, 0.5 * TL, 30),
        ("P/T=0.8, w/T=0.33 (5th harm. resonant, no null)", TL, TAU, 0.8 * TL, 0.33 * TL, 75),
    ]
    res = {"seed": a.seed, "partA": []}
    print("PART A  formula (Eq. 5) vs time-domain simulation")
    print("%-52s %11s %11s %9s %11s %6s" % ("point", "SD_formula", "SD_grid", "rel.dev", "SD_MC", "z_MC"))
    worst = 0.0; worst_z = 0.0
    for lab, T, tau, P, w, n in pts:
        vf = var_formula(T, tau, P, w, n)
        th = (np.arange(a.grid) + 0.5) / a.grid * T
        al = alpha_sim(th, T, tau, P, w, n)
        sg = float(np.sqrt(np.mean(al ** 2)))          # mean over theta of alpha^2 (mean must be 0)
        mg = float(np.mean(al))
        thm = rng.uniform(0, T, a.mc)
        am = alpha_sim(thm, T, tau, P, w, n)
        sm = float(np.sqrt(np.mean(am ** 2)))
        # sampling error of rms: delta-method with empirical 4th moment
        se = float(np.sqrt(np.var(am ** 2) / a.mc) / (2 * sm)) if sm > 0 else 0.0
        sf = math.sqrt(vf)
        rel = abs(sg - sf) / sf if sf > 1e-9 else abs(sg - sf)
        z = (sm - sf) / se if se > 0 else 0.0
        worst = max(worst, rel); worst_z = max(worst_z, abs(z))
        print("%-52s %11.6f %11.6f %9.2e %11.6f %6.2f" % (lab, sf, sg, rel, sm, z))
        res["partA"].append(dict(label=lab, T=T, tau=tau, P=P, w=w, n=n, sd_formula=sf, sd_grid=sg,
                                 mean_grid=mg, rel_dev=rel, sd_mc=sm, z_mc=z))
    okA = worst < 1e-3 and worst_z < 4
    res["partA_max_rel_dev"] = worst; res["partA_max_abs_z"] = worst_z; res["partA_verdict"] = "PASS" if okA else "FAIL"
    print("max rel. dev (grid) = %.3e ; max |z| (MC) = %.2f  ->  %s\n" % (worst, worst_z, res["partA_verdict"]))

    # Part B
    print("PART B  SD of 30 runs in the two locked log cells (same w/T = 0.5, Delta_n = 1)")
    reps = 20000
    A = math.sqrt(2 * var_formula(TL, TAU, TL, 0.5 * TL, 60))  # essentially one sinusoid
    sf = math.sqrt(var_formula(TL, TAU, TL, 0.5 * TL, 60))
    th = np.linspace(0, TL, 4001)[:-1]
    al = alpha_sim(th, TL, TAU, TL, 0.5 * TL, 60)
    idx = rng.integers(0, len(th), size=(reps, 2, 30))
    s = al[idx].std(axis=2, ddof=1)
    r = s / sf
    q = np.quantile(r[:, 0], [0.025, 0.975])
    obs1, obs2 = 34.248, 27.669
    pd = float(np.mean(np.abs(s[:, 0] - s[:, 1]) >= (obs1 - obs2) / 100))
    print("  SD_formula = %.4f ; 95 %% band of SDobs/SDpred (30 runs, pure aliasing) = [%.3f; %.3f]" % (sf, q[0], q[1]))
    print("  SD of ratio = %.4f ; P(|SD1-SD2| >= %.3f) = %.4f" % (r[:, 0].std(), (obs1 - obs2) / 100, pd))
    res["partB"] = dict(sd_formula=sf, band=[float(q[0]), float(q[1])], sd_ratio=float(r[:, 0].std()),
                        p_diff=pd, obs=[obs1, obs2])
    # share of q=1
    q1 = 2 * sinc(0.5) ** 2 / (1 + (2 * np.pi * TAU / TL) ** 2)
    print("  share of harmonic q=1 in the locked-cell variance = %.4f  (|H(1/T)| = %.4f)\n" %
          (q1 / sf ** 2, 1 / math.sqrt(1 + (2 * np.pi * TAU / TL) ** 2)))
    res["partB"]["share_q1"] = float(q1 / sf ** 2)

    # Part C
    print("PART C  cell with the spectral null (log, unlocked, P/T=0.8, w/P=0.5, n=75)")
    P, n = 0.801, 75; w = 0.5 * P
    print("  K-type check: q*P/T for q=1..8 :", ", ".join("%.3f" % (qq * P / TL) for qq in range(1, 9)))
    rows = []
    for dw_ms in [0, 1, 2, 5, 10, 14, 20, 30]:
        v = var_formula(TL, TAU, P, w + dw_ms * 1e-3, n)
        rows.append((dw_ms, math.sqrt(v) * 100))
        print("  width error %+5.0f ms (rectangular) -> SD_V = %.3f %%" % (dw_ms, rows[-1][1]))
    for tr_ms in [5, 20, 50]:
        tr = tr_ms * 1e-3
        v = var_formula(TL, TAU, P, w, n, shape=lambda f: sinc(f * w) * sinc(f * tr))
        print("  symmetric trapezoid, edge %2d ms, same area  -> SD_V = %.3f %%  (null kept)" % (tr_ms, math.sqrt(v) * 100))
    # droop: top decays linearly by fraction d over the pulse (first-order harmonic leak)
    for d in [0.02, 0.05, 0.10]:
        def shp(f, d=d):
            # FT magnitude of unit-area pulse with linear tilt: numeric
            t = np.linspace(0, w, 4001)
            p = 1 + d * (0.5 - t / w)
            return np.array([abs(np.trapz(p * np.exp(-2j * np.pi * ff * t), t)) / w for ff in np.atleast_1d(f)])
        qq = np.arange(1, 41, dtype=float)
        v = float(2 * np.sum(shp(qq / TL) ** 2 * dirichlet2(n, qq * P / TL) / (1 + (2 * np.pi * qq * TAU / TL) ** 2)))
        print("  linear tilt of the pulse top by %4.0f %%         -> SD_V = %.3f %%" % (d * 100, math.sqrt(v) * 100))
    print("  manuscript: observed 0.408 %, predicted 0.121 %, post hoc Fourier estimate 0.35 %\n")
    res["partC"] = dict(width_error_ms_sd_pct=rows)

    # Part D
    print("PART D  floor-only null (V := 0) on the numbers printed in Table 7")
    tab = [("log locked .25", 30.643, 0.240, 34.248, 0.83, 1.15), ("CVRF locked .25", 0.147, 0.147, 0.169, 0.74, 1.41),
           ("log locked .50", 30.799, 0.121, 27.669, 0.83, 1.15), ("CVRF locked .50", 0.058, 0.074, 0.102, 0.72, 1.48),
           ("log unl .25", 0.128, 0.241, 0.304, 0.69, 1.55), ("CVRF unl .25", 0.056, 0.147, 0.137, 0.68, 1.60),
           ("log unl .50", 0.001, 0.121, 0.408, 0.65, 1.65), ("CVRF unl .50", 0.042, 0.074, 0.113, 0.70, 1.55)]
    rowsD = []
    print("  %-16s %8s %8s %8s %12s %12s %10s" % ("cell", "SD_V", "floor", "obs", "obs/pred", "obs/floor", "V share"))
    for lab, v, fl, ob, lo, hi in tab:
        pred = math.hypot(v, fl)
        share = v ** 2 / pred ** 2
        inb_f = lo <= ob / fl <= hi
        print("  %-16s %8.3f %8.3f %8.3f %12.2f %9.2f %-3s %9.3f" % (lab, v, fl, ob, ob / pred, ob / fl, "in" if inb_f else "out", share))
        rowsD.append(dict(cell=lab, obs_over_pred=ob / pred, obs_over_floor=ob / fl, floor_only_in_band=bool(inb_f), v_share=share))
    nin = sum(r["floor_only_in_band"] for r in rowsD[1:2] + rowsD[3:])
    print("  floor-only model, 6 non-locked-log cells, author's band limits reused: %d of 6 in band" % nin)
    print("  formula+floor model, same 6 cells: 5 of 6 in band (Table 7)\n")
    res["partD"] = dict(rows=rowsD, floor_only_in_of_6=int(nin))

    # Part E
    print("PART E  HYPOTHETICAL discrete chain (reviewer's sensitivity model; NOT the author's model)")
    Navg = 64; T_round = TC / Navg; Tc_in = T_round / 6.0
    acoef = 1 - math.exp(-T_round / TAU)
    print("  assumed: one conversion of %.3f ms every %.3f ms (kappa_in = %.3f), recursive average a = %.5f (tau = %.3f s)"
          % (Tc_in * 1e3, T_round * 1e3, Tc_in / T_round, acoef, TAU))
    def chain(P, w, n, runs):
        out = np.empty(runs)
        tend = n * P + 12 * TAU
        J = int(tend / T_round) + 2
        for r_ in range(runs):
            phi = rng.uniform(0, T_round); theta = rng.uniform(0, TL)
            t0 = phi + np.arange(J) * T_round            # conversion start
            # mean of g over [t0, t0+Tc_in]: overlap with pulses
            u0 = np.mod(t0, P); pidx = np.floor(t0 / P)
            # overlap of [u0,u0+Tc_in] with [0,w] within the same period (Tc_in << P-w)
            ov = np.clip(np.minimum(u0 + Tc_in, w) - np.minimum(u0, w), 0, None)
            ov += np.clip(u0 + Tc_in - P, 0, None) * ((pidx + 1) < n)   # wrap into next pulse
            ov[(pidx >= n) | (t0 < 0)] = 0.0
            x = ov / Tc_in
            # recursive average
            from_lfilter = np.empty(J); acc = 0.0
            for j in range(J):
                acc += acoef * (x[j] - acc); from_lfilter[j] = acc
            tupd = t0 + Tc_in                             # register updated at end of conversion
            ticks = np.arange(0, int(tend / TL) + 1) * TL + theta
            ii = np.searchsorted(tupd, ticks, side="right") - 1
            val = np.where(ii >= 0, from_lfilter[np.clip(ii, 0, J - 1)], 0.0)
            qlog = TL * val.sum(); qref = T_round * from_lfilter.sum()
            out[r_] = qlog / qref - 1
        return out
    rowsE = []
    for lab, P, w, n in [("log locked .25", 2 * TL, 0.5 * TL, 30), ("log locked .50", TL, 0.5 * TL, 60),
                         ("log unl .25", 1.767, 0.25 * 1.767, 34), ("log unl .50", 0.801, 0.4005, 75)]:
        al = chain(P, w, n, 400)
        sf = math.sqrt(var_formula(TL, TAU, P, w, n))
        print("  %-16s SD discrete chain = %8.4f %%   Eq.(5) = %8.4f %%   ratio = %.3f" % (lab, al.std(ddof=1) * 100, sf * 100, al.std(ddof=1) / sf if sf > 1e-6 else float('nan')))
        rowsE.append(dict(cell=lab, sd_chain_pct=float(al.std(ddof=1) * 100), sd_eq5_pct=sf * 100))
    res["partE"] = dict(assumed=dict(Navg=Navg, T_round=T_round, Tc_in=Tc_in, a=acoef), rows=rowsE)
    json.dump(res, open(a.out, "w"), indent=1)
    print("\nVERDICT Eq.(5):", res["partA_verdict"])

if __name__ == "__main__":
    main()
