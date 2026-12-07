"""K2 (DRAFT, not hashed): Orin INA3221 chain as an integrate-and-skip monitor.

One read path only: a single process reads the INA3221 result register of the GPU rail at >= 1 kHz and records the
instants at which a new averaged result appears (CVRF-synchronous samples). The 1 Hz log is NOT read from sysfs in
parallel (I2C pointer race seen at 24.8 W); it is reconstructed in software from the same samples with the measured
semantics (tick period T_log, lag, latest completed average). Parameters marked CHAR are measured before the grid.

Semantics model (to be confirmed by CHAR):
  - every averaged result covers T_avg (~419 ms, CHAR) of conversions; inside it the GPU-rail shunt is converted in
    slots of t_conv every t_slot_cycle (fraction kappa_int = t_conv / t_slot_cycle, nominally 1/6, CHAR);
  - the continuous path uses every averaged result, weighted by its own period (window-level kappa ~ 1);
  - the 1 Hz log takes, at each tick, the latest result completed at least `lag` before the tick, weighted by T_log.
"""
import numpy as np


# ---------------------------------------------------------------- read path (offline helpers)
def update_instants(t_s, raw):
    """Instants where the register value changes = arrivals of new averaged results (CVRF proxy).
    A value can repeat by chance; CHAR uses the CVRF bit itself when available."""
    t_s, raw = np.asarray(t_s, float), np.asarray(raw)
    idx = np.nonzero(np.diff(raw) != 0)[0] + 1
    return t_s[idx], raw[idx]


def period_fit(t_upd, nominal_s, tol=0.25):
    """Least-squares period over update instants; ignores gaps that are not ~ a multiple of the nominal period."""
    d = np.diff(t_upd)
    m = np.round(d / nominal_s)
    ok = (m >= 1) & (np.abs(d / np.maximum(m, 1) - nominal_s) < tol * nominal_s)
    k = np.concatenate([[0], np.cumsum(m)])[: len(t_upd)]
    use = np.concatenate([[True], ok])
    A = np.vstack([k[use], np.ones(use.sum())]).T
    T, t0 = np.linalg.lstsq(A, t_upd[use], rcond=None)[0]
    resid = t_upd[use] - (t0 + T * k[use])
    return dict(T=float(T), t0=float(t0), n=int(use.sum()), resid_rms=float(np.sqrt(np.mean(resid ** 2))))


# ---------------------------------------------------------------- observation windows
def result_windows(t_start, t_end, T_avg, phase, t_slot_cycle, t_conv, slot_offset=0.0):
    """List of averaged results: (end_time, [sub-intervals observed by the GPU-rail shunt])."""
    out = []
    e = phase + np.ceil((t_start - phase) / T_avg) * T_avg
    while e <= t_end + T_avg:
        s = e - T_avg
        k0 = np.floor((s - slot_offset) / t_slot_cycle)
        subs = []
        k = k0
        while True:
            a = slot_offset + k * t_slot_cycle
            if a >= e:
                break
            b = a + t_conv
            if b > s:
                subs.append((max(a, s), min(b, e)))
            k += 1
        out.append((e, subs))
        e += T_avg
    return out


def overlap(subs, pulses):
    """Observed charge fraction: sum over sub-intervals of overlap with the pulse set (normalised current 0/1)."""
    tot, dur = 0.0, 0.0
    for a, b in subs:
        dur += b - a
        for p0, p1 in pulses:
            lo, hi = max(a, p0), min(b, p1)
            if hi > lo:
                tot += hi - lo
    return tot, dur


def pulses_train(t0, P, w, n):
    return [(t0 + i * P, t0 + i * P + w) for i in range(n)]


def alpha_paths(t0, P, w, n, sem, theta_clk):
    """alpha of the continuous path and of the reconstructed 1 Hz log, for normalised current (0 off, 1 on)."""
    T_avg, T_log, lag = sem['T_avg'], sem['T_log'], sem['lag']
    t_end = t0 + n * P
    # conversion slots are clocked by the same oscillator as the averaging windows: slot grid tied to theta_clk
    res = result_windows(t0 - 2 * T_avg, t_end + 2 * T_avg, T_avg, theta_clk, sem['t_slot_cycle'], sem['t_conv'],
                         theta_clk + sem.get('slot_offset', 0.0))
    ends = np.array([e for e, _ in res])
    means = []
    for e, subs in res:
        q, d = overlap(subs, [(a, b) for a, b in pulses_train(t0, P, w, n)])
        means.append(q / d if d > 0 else 0.0)
    means = np.array(means)
    Qref = n * w
    a_cont = T_avg * means.sum() / Qref - 1
    ticks = sem['log_phase'] + np.arange(np.floor((t0 - 3 * T_log - sem['log_phase']) / T_log),
                                         np.ceil((t_end + 3 * T_log - sem['log_phase']) / T_log) + 1) * T_log
    idx = np.searchsorted(ends, ticks - lag, side='right') - 1
    idx = idx[idx >= 0]
    a_log = T_log * means[idx].sum() / Qref - 1
    return a_cont, a_log


def sd_pred_numeric(P, w, n, sem, n_theta=256, seed=0):
    """Law prediction for both paths: SD over a uniform phase of the load against the two clocks (numerical
    evaluation of the thinned Model 2 with the measured semantics). Noise and u_norm are added in quadrature by
    the caller (budget of Eq. 4)."""
    rng = np.random.default_rng(seed)
    ac, al = [], []
    for _ in range(n_theta):
        th = rng.uniform(0, sem['T_avg'])
        ph = rng.uniform(0, sem['T_log'])
        s = dict(sem, log_phase=ph)
        c, l = alpha_paths(0.0, P, w, n, s, th)
        ac.append(c); al.append(l)
    return float(np.std(ac)), float(np.std(al)), float(np.mean(al))


def beat_K(T_cyc, P, n_windows, b_max=8):
    """Beat count against the observation cycle (log tick or averaging period): min_b N|b*T/P - a|."""
    rho = T_cyc / P
    best = np.inf
    for b in range(1, b_max + 1):
        a = round(b * rho)
        if a == 0:
            continue
        best = min(best, n_windows * abs(b * rho - a))
    return float(best)


def sd_indep(P, w, n, sem):
    """Model 1 (independent windows) for the log path: binomial-like spread of the window means, 1/sqrt(N)."""
    D = w / P
    N = max(1, int(round(n * P / sem['T_log'])))
    return float(np.sqrt(D * (1 - D) / N) / D)
