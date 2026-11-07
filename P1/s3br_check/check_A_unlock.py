"""S3b-R part A: lock definition and budget rule 0 (THEORY_22_v2 §4.3).
Independent sweep (denser than P1b, larger b), Model 1 and Model 2, MC confirmation with >= 3 seeds.
Usage: python check_A_unlock.py --seed 22 --n-seeds 3
Writes out_A_unlock.txt and out_A_points.csv next to this file.
"""
import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_r as R  # noqa: E402
from common_r import C  # noqa: E402

HERE = Path(__file__).resolve().parent
P1 = HERE.parent
LOG = []


def say(s=''):
    print(s)
    LOG.append(s)


def load_grid():
    rows = list(csv.DictReader(open(P1 / 'E1_GRID_v2.csv', encoding='utf-8')))
    return [r for r in rows if r['feasible'] == '1']


def sweep_cell(w, P0, span=0.05, npts=4001, M=4000):
    """Sweep P in P0*(1 +- span). Returns dict of arrays."""
    P = P0 * np.linspace(1 - span, 1 + span, npts)
    N = R.N_WIN
    var = R.var_M1_vec(w, P, R.TC_MS, R.TR_MS, N, M=M)
    x = w / R.TC_MS
    D = w / P
    s1 = np.array([R.sigma1_abs(x, d) for d in D])
    ratio = np.sqrt(var) / (s1 / np.sqrt(N))
    kmin_auth = np.empty(npts)
    b_auth = np.empty(npts, dtype=int)
    kmin_loose = np.empty(npts)
    for i, p in enumerate(P):
        k, b, _, _ = R.k_min_def(w, p, R.TC_MS, R.TR_MS, N, frac=0.25, bfloor=8, bmult=4.0, M=M)
        kmin_auth[i], b_auth[i] = k, b
        k2, _, _, _ = R.k_min_def(w, p, R.TC_MS, R.TR_MS, N, frac=0.02, bfloor=40, bmult=10.0, M=M)
        kmin_loose[i] = k2
    return dict(P=P, rho=R.TR_MS / P, D=D, x=np.full(npts, x), var=var, s1=s1, ratio=ratio,
                kmin=kmin_auth, b=b_auth, kmin_loose=kmin_loose)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=22)
    ap.add_argument('--n-seeds', type=int, default=3)
    ap.add_argument('--npts', type=int, default=4001)
    ap.add_argument('--draws', type=int, default=100000)
    a = ap.parse_args()
    t0 = time.time()
    N = R.N_WIN
    thr = R.K_UNLOCK
    say(f'S3b-R A: N={N}, Tc={R.TC_MS} ms, Tr={R.TR_MS} ms, K_unlock=sqrt(N)/pi={thr:.4f}; seeds {a.seed}..{a.seed + a.n_seeds - 1}')

    # A.0 sanity: Fourier sum == sigma1^2 (closed form) and Fourier == time-domain double sum at a locked and an unlocked point
    say('\n[A.0] sanity of my own routes')
    for (x, D) in [(0.5, 0.25), (1.0, 0.25), (3.0, 0.10), (0.2, 0.10), (4.405, 0.25)]:
        w = x * R.TC_MS
        P = w / D
        Wb, s1sq = R.weights_by_b(w, P, R.TC_MS, 8, M=40000)
        say(f'  x={x} D={D}: sum_m W_m={s1sq:.6e} vs sigma1^2={R.sigma1_abs(x, D) ** 2:.6e} (rel diff {abs(s1sq / R.sigma1_abs(x, D) ** 2 - 1):.1e})')
        for dP in (0.0, 0.00227, 0.013):
            Pp = P * (1 + dP)
            vF = R.var_M1_vec(w, Pp, R.TC_MS, R.TR_MS, N, M=40000)[0]
            vF4 = R.var_M1_vec(w, Pp, R.TC_MS, R.TR_MS, N, M=4000)[0]
            vT = R.var_M1_time(w, Pp, R.TC_MS, np.arange(N) * R.TR_MS)
            say(f'    dP={dP:+.5f}: Fourier(M=4e4) {vF:.6e}  Fourier(M=4e3) {vF4:.6e}  time-domain {vT:.6e}  rel {abs(vT / vF - 1) if vF > 0 else abs(vT - vF):.1e}')

    # A.1/A.2 sweep around every feasible grid cell
    say(f'\n[A.1-A.2] sweep +-5 % of P around every feasible E1_GRID_v2 cell, {a.npts} points each, b <= max(8, 4/rho) [author] and loose variant')
    grid = load_grid()
    allpts = []
    for g in grid:
        w = float(g['w_ms'])
        P0 = float(g['P_ms'])
        s = sweep_cell(w, P0, npts=a.npts)
        for i in range(len(s['P'])):
            allpts.append((g['point_id'], w, s['P'][i], s['rho'][i], s['x'][i], s['D'][i], s['ratio'][i], s['kmin'][i], s['b'][i], s['kmin_loose'][i]))
        unl = s['kmin'] >= thr
        rmax_unl = s['ratio'][unl].max() if unl.any() else float('nan')
        rmax_lock = s['ratio'][~unl].max() if (~unl).any() else float('nan')
        say(f'  {g["point_id"]:<26} w={w:7.2f} P0={P0:9.3f} rho0={R.TR_MS / P0:.4f}: unlocked {unl.sum():4d}/{len(unl)} pts, max ratio unlocked {rmax_unl:.3f}, locked {rmax_lock:.2f}')
    arr = np.array([(p[6], p[7], p[9]) for p in allpts])
    ratio, kmin, kmin_l = arr[:, 0], arr[:, 1], arr[:, 2]
    unl = kmin >= thr
    say(f'\n  TOTAL points {len(allpts)}: unlocked {unl.sum()}, locked {(~unl).sum()}')
    say(f'  (a) max ratio in unlocked domain (author definition) = {ratio[unl].max():.4f}   [P1b reports 0.884]')
    say(f'      max ratio in locked domain = {ratio[~unl].max():.3f}   [P1b reports 20.99]')
    bad = unl & (ratio > 1)
    n_bad_grid = int(bad.sum())
    say(f'  (a) counterexamples (unlocked by definition AND ratio > 1): {bad.sum()}')
    unl_l = kmin_l >= thr
    say(f'  (b) loose definition (W_b >= 0.02 s1^2/N, b <= max(40, 10/rho)): unlocked {unl_l.sum()}; max ratio unlocked {ratio[unl_l].max():.4f}')
    moved = unl & ~unl_l
    say(f'      points unlocked by author def but locked by loose def: {moved.sum()}; their max ratio {ratio[moved].max() if moved.any() else float("nan"):.4f}')
    # (c) bins
    say('\n  (c) K_min bins -> max ratio (author definition):')
    for lo, hi in [(0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, thr), (thr, 10), (10, 20), (20, 1e9)]:
        sel = (kmin >= lo) & (kmin < hi)
        if sel.any():
            say(f'     [{lo:.2f}; {hi if hi < 1e8 else "inf"}): n={sel.sum():6d} max ratio {ratio[sel].max():.3f}  mean ratio {ratio[sel].mean():.3f}')
    # top unlocked points
    idx = np.argsort(-np.where(unl, ratio, -1))[:8]
    unl_g, ratio_g = unl.copy(), ratio.copy()
    say('\n  top-8 unlocked points by ratio:')
    for i in idx:
        p = allpts[i]
        say(f'     {p[0]:<26} P={p[2]:9.4f} rho={p[3]:.5f} x={p[4]:.3f} D={p[5]:.4f} ratio={p[6]:.4f} K_min={p[7]:.2f} (b={p[8]}) K_min_loose={p[9]:.2f}')
    with open(HERE / 'out_A_points.csv', 'w', newline='', encoding='utf-8') as f:
        wr = csv.writer(f)
        wr.writerow(['cell', 'w_ms', 'P_ms', 'rho', 'x', 'D', 'ratio', 'K_min_author', 'b_at_min', 'K_min_loose'])
        for p in allpts:
            wr.writerow([p[0], f'{p[1]:.4f}', f'{p[2]:.6f}', f'{p[3]:.6f}', f'{p[4]:.4f}', f'{p[5]:.6f}', f'{p[6]:.5f}', f'{p[7]:.4f}', p[8], f'{p[9]:.4f}'])

    # A.2b global sweep: for each pulse width of the grid, P from w/0.5 to w/0.02 (rho from 2D/x), log-spaced
    say('\n[A.2b] global sweep per pulse width: D from 0.02 to 0.5 (20001 log-spaced P); author definition vs a fixed definition')
    say('       fixed definition = same weight threshold 1/4 s1^2/N, but b up to max(64, 16/rho) (no small b cap)')
    glob_bad = 0
    glob_bad_fix = 0
    glob_max = 0.0
    glob_max_fix = 0.0
    glob_rows = []
    for x in [0.2, 0.5, 1.0, 1.5, 2.0, 3.0, 4.405]:
        w = x * R.TC_MS
        P = np.exp(np.linspace(np.log(w / 0.5), np.log(w / 0.02), 20001))
        var = R.var_M1_vec(w, P, R.TC_MS, R.TR_MS, N, M=4000)
        D = w / P
        s1 = np.array([R.sigma1_abs(x, d) for d in D])
        ok = s1 > 1e-12
        ratio = np.where(ok, np.sqrt(var) / np.where(ok, s1, 1) * np.sqrt(N), 0.0)
        kk = [R.k_min_def(w, p, R.TC_MS, R.TR_MS, N) for p in P]
        km = np.array([k[0] for k in kk])
        kb = np.array([k[1] for k in kk])
        kmf = np.array([R.k_min_def(w, p, R.TC_MS, R.TR_MS, N, frac=0.25, bfloor=64, bmult=16.0)[0] for p in P])
        unl = (km >= thr) & ok
        unlf = (kmf >= thr) & ok
        bad = unl & (ratio > 1)
        badf = unlf & (ratio > 1)
        glob_bad += bad.sum()
        glob_bad_fix += badf.sum()
        mx = ratio[unl].max() if unl.any() else float('nan')
        mxf = ratio[unlf].max() if unlf.any() else float('nan')
        glob_max = max(glob_max, mx)
        glob_max_fix = max(glob_max_fix, mxf)
        i = np.argmax(np.where(unl, ratio, -1))
        lockmax = ratio[~unl & ok].max() if (~unl & ok).any() else float('nan')
        say(f'  x={x:5.3f}: author def: unlocked {unl.sum():5d}/{ok.sum()}, max ratio unlocked {mx:.4f} at D={D[i]:.4f} rho={R.TR_MS / P[i]:.5f} K_min={km[i]:.2f} (b={kb[i]}); counterexamples {bad.sum()}; max ratio locked {lockmax:.2f}')
        say(f'           fixed def : unlocked {unlf.sum():5d}, max ratio unlocked {mxf:.4f}; counterexamples {badf.sum()}')
        for j in np.where(bad)[0]:
            glob_rows.append((x, D[j], R.TR_MS / P[j], ratio[j], km[j], kb[j], kmf[j], R.k_min_def(w, P[j], R.TC_MS, R.TR_MS, N, frac=0.25, bfloor=64, bmult=16.0)[1]))
    say(f'  GLOBAL author def: max ratio unlocked {glob_max:.4f}; counterexamples {glob_bad}')
    say(f'  GLOBAL fixed  def: max ratio unlocked {glob_max_fix:.4f}; counterexamples {glob_bad_fix}')
    say('  counterexamples to the author definition (x, D, rho, ratio, K_min_author (b), K_min_fixed (b)):')
    seen = set()
    for r in glob_rows:
        key = (r[0], round(r[2], 3))
        if key in seen:
            continue
        seen.add(key)
        say(f'     x={r[0]} D={r[1]:.4f} rho={r[2]:.5f} ratio={r[3]:.4f} K_min_author={r[4]:.2f} (b={r[5]})  K_min_fixed={r[6]:.2f} (b={r[7]})')
    say(f'  (distinct resonances among counterexamples: {len(seen)}; raw points {len(glob_rows)})')

    # A.3 MC confirmation of the worst unlocked point (grid sweep) and of one locked point, 3 seeds
    say(f'\n[A.3] MC confirmation (uniform phase, {a.draws} draws x {a.n_seeds} seeds)')
    i = idx[0]
    p = allpts[i]
    checks = [('worst unlocked', p[1], p[2])]
    j = int(np.argmax(np.where(~unl_g, ratio_g, -1)))
    q = allpts[j]
    checks.append(('worst locked', q[1], q[2]))
    # x=3, D=0.10 nominal (the rho=1/15 cell that P1b says it missed twice)
    checks.append(('x3_D10 nominal', 3.0 * R.TC_MS, 3.0 * R.TC_MS / 0.1015228))
    for name, w, P in checks:
        vF = R.var_M1_vec(w, P, R.TC_MS, R.TR_MS, N, M=40000)[0]
        x = w / R.TC_MS
        D = w / P
        s1 = R.sigma1_abs(x, D)
        km, b, _, _ = R.k_min_def(w, P, R.TC_MS, R.TR_MS, N)
        sds = []
        for s in range(a.n_seeds):
            rng = np.random.default_rng(a.seed + s)
            e = R.eps_N_mc(rng, w, P, R.TC_MS, R.TR_MS, N, a.draws)
            sds.append(e.std(ddof=1))
        sds = np.array(sds)
        se = sds.mean() / np.sqrt(2 * (a.draws - 1))
        z = (sds.mean() - np.sqrt(vF)) / (se / np.sqrt(a.n_seeds))
        say(f'  {name:<16} w={w:.3f} P={P:.4f} rho={R.TR_MS / P:.5f} K_min={km:.2f}(b={b}): SD formula {np.sqrt(vF):.6f}, MC {sds.mean():.6f} (seeds {np.array2string(sds, precision=6)}), z={z:+.2f}; ratio formula {np.sqrt(vF) / (s1 / np.sqrt(N)):.4f}, ratio MC {sds.mean() / (s1 / np.sqrt(N)):.4f}')

    # A.4 Model 2 (E1 estimator, all windows counted, n pulses in 60 s) against the same rule
    say('\n[A.4] Model 2 (E1 estimator) at nominal grid cells and over the +-5 pct sweep: SD(r_n) / (sigma1/(D sqrt N))')
    say('     cell                        n   sd_pred(csv)  SD_M1_nom   SD_M2_nom   ratio_M2_nom  K_min  max ratio_M2 over unlocked sweep pts')
    m2_bad = 0
    m2_max = 0.0
    for g in grid:
        w = float(g['w_ms'])
        P0 = float(g['P_ms'])
        x = w / R.TC_MS
        n = int(np.floor(60000.0 / P0))
        D0 = w / P0
        s10 = R.sigma1_abs(x, D0)
        sdM1 = np.sqrt(R.var_M1_vec(w, P0, R.TC_MS, R.TR_MS, N, M=4000)[0]) / D0
        sdM2 = np.sqrt(C.RV_n_fourier(w, P0, R.TC_MS, R.TR_MS, n, Q=4000))
        rM2 = sdM2 / (s10 / (D0 * np.sqrt(N)))
        km0, _, _, _ = R.k_min_def(w, P0, R.TC_MS, R.TR_MS, N)
        # sweep (coarser: 801 pts)
        P = P0 * np.linspace(0.95, 1.05, 801)
        rr = []
        for p in P:
            k, _, _, _ = R.k_min_def(w, p, R.TC_MS, R.TR_MS, N)
            if k >= thr:
                d = w / p
                s1 = R.sigma1_abs(x, d)
                nn = int(np.floor(60000.0 / p))
                v2 = C.RV_n_fourier(w, p, R.TC_MS, R.TR_MS, nn, Q=4000)
                rr.append(np.sqrt(v2) / (s1 / (d * np.sqrt(N))))
        rr = np.array(rr) if rr else np.array([np.nan])
        m2_max = max(m2_max, np.nanmax(rr))
        m2_bad += int(np.nansum(rr > 1))
        say(f'  {g["point_id"]:<26} {n:4d}   {float(g["sd_pred"]) if g["sd_pred"] else float("nan"):.6f}   {sdM1:.6f}   {sdM2:.6f}   {rM2:.4f}      {km0:6.2f}   {np.nanmax(rr):.4f}')
    say(f'  Model 2: max ratio over unlocked sweep points {m2_max:.4f}; points > 1: {m2_bad}')

    # A.5 Rule 2 vs T_r drift inside a run (does max over fixed rho bound the drifting case?)
    say('\n[A.5] Rule 2: SD with T_r drifting linearly inside the run (rho sweeps rho_hat +- U) vs max over fixed rho on that interval (exact C_f double sum)')
    for (x, D, U_rel) in [(0.5, 0.25, 0.002), (0.5, 0.25, 0.01), (1.0, 0.25, 0.005), (3.0, 0.10, 0.003), (0.2, 0.10, 0.002)]:
        w = x * R.TC_MS
        P = w / D
        rho_hat = R.TR_MS / P
        rhos = rho_hat * np.linspace(1 - U_rel, 1 + U_rel, 401)
        sd_fixed = np.sqrt(np.array([R.var_M1_time(w, P, R.TC_MS, np.arange(N) * (r * P)) for r in rhos]))
        # drifting: T_r(k) ramps from rho_hat(1-U) to rho_hat(1+U) over the run
        Trk = P * rho_hat * (1 - U_rel + 2 * U_rel * np.arange(N) / (N - 1))
        times = np.concatenate([[0.0], np.cumsum(Trk[:-1])])
        sd_drift = np.sqrt(R.var_M1_time(w, P, R.TC_MS, times))
        say(f'  x={x} D={D} U(rho)={U_rel:.3%}: max_fixed {sd_fixed.max() / D:.4f}, min_fixed {sd_fixed.min() / D:.4f}, drifting {sd_drift / D:.4f}, ratio drift/max {sd_drift / sd_fixed.max():.3f}')

    say(f'\nruntime {time.time() - t0:.0f} s')
    (HERE / 'out_A_unlock.txt').write_text('\n'.join(LOG) + '\n', encoding='utf-8')
    json.dump(dict(seed=a.seed, n_seeds=a.n_seeds, npts=a.npts, draws=a.draws, K_unlock=thr,
                   max_ratio_unlocked_grid=float(ratio_g[unl_g].max()), max_ratio_locked_grid=float(ratio_g[~unl_g].max()),
                   n_counterexamples_grid=int(n_bad_grid), max_ratio_unlocked_global=float(glob_max), n_counterexamples_global=int(glob_bad),
                   max_ratio_unlocked_global_fixed=float(glob_max_fix), n_counterexamples_global_fixed=int(glob_bad_fix), counterexamples=[list(map(float, r)) for r in glob_rows],
                   max_ratio_M2_unlocked=float(m2_max), n_M2_over_1=int(m2_bad)),
              open(HERE / 'out_A_summary.json', 'w', encoding='utf-8'), indent=1)


if __name__ == '__main__':
    main()
