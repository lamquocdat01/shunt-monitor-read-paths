#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""e1_host.py -- Topic 22 / P1b Viec 4. Host-side analysis for E1 (CP1 §5). Pure functions; no serial I/O here.

Written and tested offline (code/test_e1_host.py) only. NOT yet run on the rig.

Firmware facts used (pulse_fw-1.2, unchanged protocol):
  MDUMP <ms>  -> lines  MD,<t_us>,<raw_bus hex>,<raw_sh>,<I_mA>  then MDUMP_DONE,<n>
                 t_us = systimer time at which the meter task saw CNVR (conversion ready), latency <= CNVR_LATENCY_US.
                 MODE 111: shunt converts first, then bus; each CNVR closes one shunt + bus pair, so CNVR spacing = Tr.
  The shunt window of a conversion detected at t is [t - lat - t_bus - t_sh, t - t_bus] with lat in [0, 2500] us.
"""
import math

import numpy as np

CNVR_LATENCY_US = 2500.0


def parse_mdump(lines):
    """-> arrays t_us, raw_bus, raw_sh, I_mA. Ignores lines that are not MD,..."""
    t, b, s, i = [], [], [], []
    for ln in lines:
        if not ln.startswith('MD,'):
            continue
        f = ln.split(',')
        if len(f) != 5:
            raise ValueError('MD line has %d fields: %r' % (len(f), ln))
        t.append(int(f[1]))
        b.append(int(f[2], 16))
        s.append(int(f[3]))
        i.append(float(f[4]))
    return np.array(t, dtype=float), np.array(b), np.array(s), np.array(i)


def cnvr_period(t_us):
    """Tr from CNVR timestamps. The detection latency (poll + I2C) adds jitter of a few ms to single intervals,
    so Tr is the least-squares slope of t_k against k over unbroken runs, not a mean of differences."""
    t = np.asarray(t_us, dtype=float)
    if t.size < 3:
        raise ValueError('need >= 3 conversions')
    d = np.diff(t)
    med = float(np.median(d))
    k = np.concatenate([[0], np.cumsum(np.round(d / med))])     # index survives a missed CNVR
    A = np.vstack([k, np.ones_like(k)]).T
    (slope, icpt), res, *_ = np.linalg.lstsq(A, t, rcond=None)
    resid = t - (slope * k + icpt)
    n = len(t)
    se = float(np.sqrt(np.sum(resid ** 2) / max(n - 2, 1) / np.sum((k - k.mean()) ** 2)))
    return dict(Tr_us=float(slope), se_Tr_us=se, n=n, missed=int(k[-1] - (n - 1)), jitter_rms_us=float(resid.std()), median_diff_us=med)


def allan_tr(t_us, taus_s=(1, 2, 5, 10, 30, 60, 120, 300)):
    """Overlapping Allan deviation of the fractional frequency of the conversion clock, from CNVR timestamps.
    y_k = (Tr_k - Tr0)/Tr0 with Tr_k the k-th interval; tau = m * Tr0."""
    t = np.asarray(t_us, dtype=float)
    p = cnvr_period(t)
    Tr0 = p['Tr_us']
    k = np.concatenate([[0], np.cumsum(np.round(np.diff(t) / p['median_diff_us']))])
    x = (t - t[0]) - k * Tr0                      # phase (time error) in us, on the index grid
    out = []
    for tau in taus_s:
        m = int(round(tau * 1e6 / Tr0))
        if m < 1 or 2 * m >= len(x):
            continue
        d2 = x[2 * m:] - 2 * x[m:-m] + x[:-2 * m]
        adev = math.sqrt(0.5 * np.mean(d2 ** 2)) / (m * Tr0)
        out.append(dict(tau_s=m * Tr0 / 1e6, m=m, adev=adev, n_terms=len(d2)))
    return dict(Tr_us=Tr0, points=out)


def beats(Tr_us, P_us, N, bmax=8):
    """Beat count of the nearest low-order resonance: K = N |b rho - a|, rho = Tr/P."""
    rho = Tr_us / P_us
    best = None
    for b in range(1, bmax + 1):
        a = round(b * rho)
        if a < 1:
            continue
        K = N * abs(b * rho - a)
        if best is None or K < best[0]:
            best = (K, a, b)
    return dict(rho=rho, K=best[0], a=best[1], b=best[2])


def train_period_us(span_us, n, sum_on_us):
    """Period of the delivered train from TRAIN_DONE: span = (n - 1) P + w_last, w_last ~ sum_on / n."""
    if n < 2:
        return float('nan')
    return (span_us - sum_on_us / n) / (n - 1)


def shunt_windows(t_us, t_sh_us, t_bus_us, lat_us=CNVR_LATENCY_US / 2):
    """Best estimate of each shunt window [start, end] from its CNVR detection time (latency at mid-range)."""
    t = np.asarray(t_us, dtype=float)
    end = t - lat_us - t_bus_us
    return end - t_sh_us, end


def alpha_I_m3(t_us, I_mA, I_off_mA, I_on_mA, t0_us, t1_us, sum_on_us, Tr_us, t_sh_us, t_bus_us):
    """M3 estimator (THEORY_22_v2 Model 2): every shunt window that overlaps [t0 - Tr, t1 + Tr] is counted,
    each weighted by Tr. Marginal charge Q = Tr * sum (I_k - I_off); reference Q_ref = (I_on - I_off) * sum_on.
    alpha_I = Q / Q_ref - 1  (relative error of the marginal energy, current channel; V cancels at constant V_on)."""
    s, e = shunt_windows(t_us, t_sh_us, t_bus_us)
    sel = (e > t0_us - Tr_us) & (s < t1_us + Tr_us)
    if sel.sum() < 2:
        raise ValueError('fewer than 2 windows cover the train')
    Q = Tr_us * float(np.sum(np.asarray(I_mA)[sel] - I_off_mA))
    Qref = (I_on_mA - I_off_mA) * sum_on_us
    return dict(alpha_I=Q / Qref - 1, n_windows=int(sel.sum()), first_start_us=float(s[sel][0]), last_end_us=float(e[sel][-1]))


def predicted_var_from_starts(starts_ms, w_ms, P_ms, Tc_ms, cov_f):
    """Model 1 variance for the windows that actually occurred (real start times, any drift), uniform load phase:
    Var = (1/N^2) sum_k sum_k' C_f(s_k - s_k'). cov_f is t1_model.cov_f."""
    s = np.asarray(starts_ms, dtype=float)
    d = (s[:, None] - s[None, :]).ravel()
    return float(np.mean(cov_f(d, w_ms, P_ms, Tc_ms)))


def dcdc_bound(v_off_V, v_on_V, i_on_A, D):
    """--dcdc-check, first part (no second load needed): source resistance from plateau vs off, and a bound on the
    duty-dependent shift of V_on between plateau and train: |delta_dc| <= R_src * I_on * (1 - D) / V_on.
    The bound assumes the source responds to the average current; a bulk capacitor makes the true shift smaller."""
    r_src = (v_off_V - v_on_V) / i_on_A if i_on_A > 0 else float('nan')
    return dict(R_src_ohm=r_src, delta_dc_bound=r_src * i_on_A * (1 - D) / v_on_V if v_on_V > 0 else float('nan'))
