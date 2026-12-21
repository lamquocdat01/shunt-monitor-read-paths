#!/usr/bin/env python3
"""R2 round 2, topic 22 -- Round-2 cross-checks (after reading K2 result files).
Reads P2/k2_runs.csv, P2/numbers_k2.json, P2/k2/char_k2.json (read-only).
 X1  per-cell: SD(alpha_obs), SD(alpha_law at actual instants), SD(residual), correlation, slope
     (the slope in locked cells = observed/predicted aliasing amplitude, free of the phase sample)
 X2  floor: SD of the 15 characterisation residuals; scaled floor per cell; SD(resid) in grid / floor
 X3  phase sample of the locked cells: mean of alpha_law, z against 0
 X4  discrete chain with the REGISTERED configuration (0x7C07: 3 channels, shunt+bus, AVG 512):
     one shunt conversion of T_round/6 every T_round = T_avg/512, recursive average, 'latest value' 1 Hz log.
     Reviewer's model of the chip; compares its SD with Eq. (5) (continuous one-pole).
"""
import argparse, csv, json, math, os
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=22); ap.add_argument("--runs", type=int, default=600)
a = ap.parse_args(); rng = np.random.default_rng(a.seed)
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "P2")
rows = list(csv.DictReader(open(os.path.join(B, "k2_runs.csv"))))
num = json.load(open(os.path.join(B, "numbers_k2.json")))
ch = json.load(open(os.path.join(B, "k2", "char_k2.json")))
cells = {c["cell"]: c for c in num["cells"]}
out = {"X1": [], "seed": a.seed}
print("X1  per cell (30 runs): SD in %")
print("%-22s %8s %8s %8s %7s %7s %9s %9s" % ("cell", "SD_obs", "SD_law", "SD_res", "corr", "slope", "floor", "res/floor"))
for cfg in ["locked_D0.25", "locked_D0.50", "unlocked_D0.25", "unlocked_D0.50"]:
    rr = [r for r in rows if r["cfg"] == cfg and r["excluded"] == ""][:30]
    for path in ["log", "cvrf"]:
        o = np.array([float(r["alpha_" + path]) for r in rr]); s = np.array([float(r["alpha_%s_sim" % path]) for r in rr])
        res = o - s; c = np.corrcoef(o, s)[0, 1]; sl = np.polyfit(s, o, 1)[0]
        fl = cells["%s_%s" % (path, cfg)]["sigma_floor"]
        # bootstrap CI of slope
        bs = []
        for _ in range(4000):
            i = rng.integers(0, len(o), len(o)); bs.append(np.polyfit(s[i], o[i], 1)[0])
        lo, hi = np.quantile(bs, [0.025, 0.975])
        print("%-22s %8.3f %8.3f %8.3f %7.3f %7.3f %9.3f %9.2f   slope CI [%.3f; %.3f]  mean_obs %+.3f mean_law %+.3f" %
              (path + "_" + cfg, o.std(ddof=1) * 100, s.std(ddof=1) * 100, res.std(ddof=1) * 100, c, sl, fl * 100,
               res.std(ddof=1) / fl, lo, hi, o.mean() * 100, s.mean() * 100))
        out["X1"].append(dict(cell=path + "_" + cfg, sd_obs=o.std(ddof=1), sd_law_at_instants=s.std(ddof=1), sd_resid=res.std(ddof=1),
                              corr=c, slope=sl, slope_ci=[lo, hi], floor=fl, resid_over_floor=res.std(ddof=1) / fl,
                              mean_obs=o.mean(), mean_law=s.mean(), n=len(o)))
print()
fr = [r for r in ch["floor_rows"] if not r.get("excluded")]
rl = np.array([r["resid_log"] for r in fr]); rc = np.array([r["resid_cvrf"] for r in fr])
al = np.array([r["alpha_log"] for r in fr]); als = np.array([r["alpha_log_sim"] for r in fr])
ac = np.array([r["alpha_cvrf"] for r in fr]); acs = np.array([r["alpha_cvrf_sim"] for r in fr])
print("X2  characterisation (n=%d): SD resid log %.3f %%, cvrf %.3f %%; SD alpha_obs log %.3f %%, cvrf %.3f %%; SD alpha_law log %.3f %%, cvrf %.3f %%"
      % (len(fr), rl.std(ddof=1) * 100, rc.std(ddof=1) * 100, al.std(ddof=1) * 100, ac.std(ddof=1) * 100, als.std(ddof=1) * 100, acs.std(ddof=1) * 100))
print("    corr(obs, law) in CHAR: log %.3f, cvrf %.3f ; mean resid log %+.3f %% , cvrf %+.3f %%" %
      (np.corrcoef(al, als)[0, 1], np.corrcoef(ac, acs)[0, 1], rl.mean() * 100, rc.mean() * 100))
out["X2"] = dict(n=len(fr), sd_resid_log=rl.std(ddof=1), sd_resid_cvrf=rc.std(ddof=1), sd_obs_log=al.std(ddof=1), sd_obs_cvrf=ac.std(ddof=1),
                 corr_log=float(np.corrcoef(al, als)[0, 1]), corr_cvrf=float(np.corrcoef(ac, acs)[0, 1]))
print()
print("X3  phase sample of the locked log cells: mean(alpha_law) / (SD_law/sqrt(30))")
for x in out["X1"]:
    if x["cell"].startswith("log_locked"):
        z = x["mean_law"] / (cells[x["cell"]]["sd_law"] / math.sqrt(x["n"]))
        print("    %-20s mean_law %+.2f %%  z = %+.2f" % (x["cell"], x["mean_law"] * 100, z)); x["z_mean_law"] = z
print()
# X4
TL = ch["sysfs"]["T_log_mean"]; Tavg = ch["cvrf"]["T_avg_fit"]; tau = ch["step"]["kernel"]["tau"]
Navg = 512; Tr = Tavg / Navg; Tc = Tr * ch["step"]["config"]["kappa_comb"]
def sinc(x): return np.sinc(x)
def dir2(n, y):
    d = y - np.round(y); s = np.sin(np.pi * d); o = np.ones_like(d); m = np.abs(s) > 1e-12
    o[m] = (np.sin(np.pi * n * d[m]) / (n * s[m])) ** 2; return o
def eq5(T, tau, P, w, n):
    q = np.arange(1, 200001, dtype=float)
    return math.sqrt(float(2 * np.sum(sinc(q * w / T) ** 2 * dir2(n, q * P / T) / (1 + (2 * np.pi * q * tau / T) ** 2))))
def chain(P, w, n, runs, acoef):
    o = np.empty(runs); tend = n * P + 12 * tau; J = int(tend / Tr) + 2; j = np.arange(J)
    g = (1 - acoef) ** j
    for r_ in range(runs):
        phi = rng.uniform(0, Tr); theta = rng.uniform(0, TL)
        t0 = phi + j * Tr; u0 = np.mod(t0, P); pidx = np.floor(t0 / P)
        ov = np.clip(np.minimum(u0 + Tc, w) - np.minimum(u0, w), 0, None)
        ov = ov + np.clip(u0 + Tc - P, 0, None) * ((pidx + 1) < n)
        ov[pidx >= n] = 0.0
        x = ov / Tc
        reg = acoef * g * np.cumsum(x / g)           # recursive average, exact
        ticks = np.arange(0, int(tend / TL) + 1) * TL + theta
        ii = np.searchsorted(t0 + Tc, ticks, side="right") - 1
        val = np.where(ii >= 0, reg[np.clip(ii, 0, J - 1)], 0.0)
        o[r_] = TL * val.sum() / (Tr * reg.sum()) - 1
    return o
out["X4"] = dict(T_round=Tr, Tc=Tc, rows=[])
print("X4  discrete chain, registered config 0x7C07: conversion %.1f us every %.1f us (kappa_in = 1/6), AVG 512" % (Tc * 1e6, Tr * 1e6))
for lab_a, acoef in [("a = 1/512 (datasheet-type running average; tau = %.3f s)" % (-Tr / math.log(1 - 1 / 512)), 1 / 512),
                     ("a matched to fitted tau = %.3f s" % tau, 1 - math.exp(-Tr / tau))]:
    te = -Tr / math.log(1 - acoef)
    print("   ", lab_a)
    for c in ["locked_D0.25", "locked_D0.50", "unlocked_D0.25", "unlocked_D0.50"]:
        k = cells["log_" + c]; g_ = [x for x in json.load(open(os.path.join(B, "k2", "power_k2.json")))["configs"] if x["cfg"] == c][0]
        o = chain(g_["P"], g_["w"], g_["n"], a.runs, acoef); e = eq5(TL, te, g_["P"], g_["w"], g_["n"])
        print("      log %-15s chain SD = %8.4f %%   Eq.(5) same tau = %8.4f %%   registered SD_law = %8.4f %%   observed = %8.4f %%" %
              (c, o.std(ddof=1) * 100, e * 100, k["sd_law"] * 100, k["sd_obs"] * 100))
        out["X4"]["rows"].append(dict(a=acoef, tau=te, cfg=c, sd_chain=float(o.std(ddof=1)), sd_eq5=e, sd_law_reg=k["sd_law"], sd_obs=k["sd_obs"]))
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "r2b_k2_round2_output.json"), "w"), indent=1, default=float)
