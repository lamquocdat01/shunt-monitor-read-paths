#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""t2_baseline.py -- Topic 22 / P1. Baseline convention: T2 of P1/THEORY_22.md.

Reads (never writes) the frozen T05 factorial and the 48 h baseline statistics.
  E_tot = trapezoid of P over the work window; E_marg = E_tot - P_b * T_win.
T_win is recovered per run as (E_tong_J - E_work_J) / P_nen_W, the only duration that makes the
identity exact. It is not t_work_s: the 1 Hz logger window is quantised to whole samples.

Usage:  python code/t2_baseline.py --seed 22 --n-seeds 5
Writes: P1/t2_results.json
"""
import argparse
import csv
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / 'results_22' / 't05_factorial' / 'factorial_runs.csv'
FACT = ROOT / 'results_22' / 't05_factorial' / 'factorial_results.json'
BASE = ROOT / 'results_22' / 't05_idle48h' / 'baseline_stats.json'
ALLAN = ROOT / 'results_22' / 't05_idle48h' / 'allan.csv'
OUT = ROOT / 'P1' / 't2_results.json'
ITERS = 75000
K = 2.0


def load():
    cells = {}
    with open(RUNS, encoding='utf-8') as f:
        for r in csv.DictReader(f):
            E, Em, Pb = float(r['E_tong_J']), float(r['E_work_J']), float(r['P_nen_W'])
            cells.setdefault((r['warmup'], r['governor']), []).append(
                (E, (E - Em) / Pb, float(r['t_work_s']), float(r['tj_dau_run_C'])))
    return {k: np.array(v) for k, v in cells.items()}, Pb


def contrast(cells, weights):
    """Estimate (dE, dT) and its covariance for a linear contrast of cell means. Type A."""
    dE = dT = 0.0
    var_E = var_T = cov = 0.0
    for key, w in weights.items():
        a = cells[key]
        n = len(a)
        dE += w * a[:, 0].mean()
        dT += w * a[:, 1].mean()
        c = np.cov(a[:, 0], a[:, 1], ddof=1) / n
        var_E += w ** 2 * c[0, 0]
        var_T += w ** 2 * c[1, 1]
        cov += w ** 2 * c[0, 1]
    return dE, dT, var_E, var_T, cov


def u_y(Pb, ub, dT, var_E, var_T, cov):
    return math.sqrt(max(var_E + Pb ** 2 * var_T - 2 * Pb * cov + dT ** 2 * ub ** 2, 0.0))


def analytic_probs(dE, dT, var_E, var_T, cov, Pb, ub, k=K):
    """Normal model of the sampling distribution of (dE_hat, y_hat) at the true values (dE, y)."""
    y = dE - Pb * dT
    uy = u_y(Pb, ub, dT, var_E, var_T, cov)
    return dict(y=y, uy=uy, z=y / uy if uy else float('inf'),
                p_sign_negative=float(norm.cdf(-y / uy)) if uy else float(y < 0))


def roots(dE, dT, var_E, var_T, cov, ub, k=K):
    """A P^2 - 2 B P + C > 0 with A = dT^2 - k^2 var_T, B = dE dT - k^2 cov, C = dE^2 - k^2 (var_E + dT^2 ub^2)."""
    A = dT ** 2 - k ** 2 * var_T
    B = dE * dT - k ** 2 * cov
    C = dE ** 2 - k ** 2 * (var_E + dT ** 2 * ub ** 2)
    disc = B ** 2 - A * C
    if A == 0 or disc < 0:
        return dict(A=A, B=B, C=C, disc=disc, lo=None, hi=None)
    s = math.sqrt(disc)
    a, b = (B - s) / A, (B + s) / A
    return dict(A=A, B=B, C=C, disc=disc, lo=min(a, b), hi=max(a, b))


def synthetic(seeds, draws):
    """Decision rule on an eligible pair: S slower, lower mean power, more total energy.
    Compare the frequency of a declared robust reversal with the normal-model formula."""
    Es, Ts, Ef, Tf = 900.0, 120.0, 880.0, 110.0      # J, s. Pbar_S = 7.5 W, Pbar_F = 8.0 W, P* = 2 W
    uE, uT, rho = 2.0, 0.5, 0.8
    var_E, var_T, cov = 2 * uE ** 2, 2 * uT ** 2, 2 * rho * uE * uT
    dE, dT = Es - Ef, Ts - Tf
    Pstar = dE / dT
    out = []
    for Pb_true in [1.0, 1.5, 1.8, 2.0, 2.2, 2.5, 3.0, 4.0, 6.0]:
        for ub in [0.0134, 0.134]:
            y = dE - Pb_true * dT
            uy = u_y(Pb_true, ub, dT, var_E, var_T, cov)
            # Exact under the normal draws below: condition on P_b, y_hat is normal, integrate P_b by Gauss-Hermite.
            # The threshold uses u_y (first order, what a GUM user computes); the event dE_hat > k u(dE) is
            # certain here to within 1e-11, since dE/u(dE) = 7.
            gh_x, gh_w = np.polynomial.hermite_e.hermegauss(121)
            pb_g = Pb_true + ub * gh_x
            sd_g = np.sqrt(var_E + pb_g ** 2 * var_T - 2 * pb_g * cov)
            an = float(np.sum(gh_w * norm.cdf((-K * uy - (dE - pb_g * dT)) / sd_g)) / np.sum(gh_w))
            freq = []
            for s in seeds:
                rng = np.random.default_rng([s, int(Pb_true * 100), int(ub * 1e4)])
                L = np.linalg.cholesky(np.array([[var_E, cov], [cov, var_T]]))
                e = rng.standard_normal((draws, 2)) @ L.T
                dE_h = dE + e[:, 0]
                dT_h = dT + e[:, 1]
                Pb_h = Pb_true + ub * rng.standard_normal(draws)
                y_h = dE_h - Pb_h * dT_h
                freq.append(float(np.mean((y_h < -K * uy) & (dE_h > K * math.sqrt(var_E)))))
            m = float(np.mean(freq))
            se = math.sqrt((an * (1 - an) + 1.0 / (draws * len(seeds))) / (draws * len(seeds)))
            out.append(dict(P_b=Pb_true, u_b=ub, y=y, u_y=uy, analytic=an, mc=m, seed_min=min(freq), seed_max=max(freq),
                            se=se, z=(m - an) / se if se else 0.0, within_2se=abs(m - an) <= 2 * se + 1e-9))
    return dict(params=dict(Es=Es, Ts=Ts, Ef=Ef, Tf=Tf, uE=uE, uT=uT, rho=rho, P_star=Pstar,
                            Pbar_S=Es / Ts, Pbar_F=Ef / Tf,
                            P_star_formula=Es / Ts - (Ef / Tf - Es / Ts) * Tf / dT),
                rows=out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--n-seeds', type=int, default=5)
    ap.add_argument('--draws', type=int, default=200000)
    args = ap.parse_args()
    if args.n_seeds < 5:
        sys.exit('at least 5 seeds')
    seeds = [args.seed + i for i in range(args.n_seeds)]

    cells, Pb_W = load()
    fact = json.load(open(FACT, encoding='utf-8'))
    base = json.load(open(BASE, encoding='utf-8'))
    allan = {}
    with open(ALLAN, encoding='utf-8') as f:
        for r in csv.DictReader(f):
            allan[float(r['tau_s'])] = float(r['adev_mW_clean'])
    ub_set = dict(allan_floor_60s=allan[60.0] * 1e-3, allan_3600s=allan[3600.0] * 1e-3,
                  sd_48h=base['3_thong_ke_VDD_IN_mW']['clean']['sd'] * 1e-3)

    keys = {'CP': ('cold', 'performance'), 'CS': ('cold', 'schedutil'), 'WP': ('warm', 'performance'), 'WS': ('warm', 'schedutil')}
    summary = {}
    for name, k in keys.items():
        a = cells[k]
        E, T = a[:, 0], a[:, 1]
        summary[name] = dict(n=len(a), E_J=float(E.mean()), T_win_s=float(T.mean()), Pbar_W=float(E.mean() / T.mean()),
                             sd_E_J=float(E.std(ddof=1)), sd_T_s=float(T.std(ddof=1)),
                             corr_E_T=float(np.corrcoef(E, T)[0, 1]), t_work_s=float(a[:, 2].mean()), tj_start_C=float(a[:, 3].mean()))

    # All 6 pairs with the slower cell as A
    pairs = []
    for (na, ka), (nb, kb) in itertools.combinations(keys.items(), 2):
        a, b = summary[na], summary[nb]
        if a['T_win_s'] < b['T_win_s']:
            na, nb, ka, kb, a, b = nb, na, kb, ka, b, a
        dE, dT, vE, vT, c = contrast(cells, {ka: 1.0, kb: -1.0})
        rec = dict(slower=na, faster=nb, dE_J=dE, dT_s=dT, u_dE_J=math.sqrt(vE), u_dT_s=math.sqrt(vT), cov=c,
                   Pbar_slower_W=a['Pbar_W'], Pbar_faster_W=b['Pbar_W'],
                   same_sign=bool(dE * dT > 0), P_star_W=dE / dT if dT else None,
                   slower_has_lower_power=bool(a['Pbar_W'] < b['Pbar_W']),
                   eligible_physical_reversal=bool(dE * dT > 0 and a['Pbar_W'] < b['Pbar_W']))
        rec['dE_marg_J'] = dE - Pb_W * dT
        rec['reversal_at_Pb'] = bool(dE * rec['dE_marg_J'] < 0)
        per = {}
        for ub_name, ub in ub_set.items():
            if ub is None:
                continue
            per[ub_name] = dict(u_b_W=ub, **analytic_probs(dE, dT, vE, vT, c, Pb_W, ub),
                                dT_times_ub_J=abs(dT) * ub,
                                dist_to_Pstar_in_ub=abs(Pb_W - dE / dT) / ub if dT else None,
                                roots=roots(dE, dT, vE, vT, c, ub))
        rec['u_b'] = per
        pairs.append(rec)

    # Main effects, verified against the frozen JSON
    w_warm = {keys['WP']: .5, keys['WS']: .5, keys['CP']: -.5, keys['CS']: -.5}
    w_gov = {keys['CP']: .5, keys['WP']: .5, keys['CS']: -.5, keys['WS']: -.5}
    effects = {}
    for name, w, js in (('warmup', w_warm, 'hieu_ung_warmup'), ('governor', w_gov, 'hieu_ung_governor')):
        dE, dT, vE, vT, c = contrast(cells, w)
        Ebar = np.mean([summary[n]['E_J'] for n in keys])
        Tbar = np.mean([summary[n]['T_win_s'] for n in keys])
        Em = Ebar - Pb_W * Tbar
        y = dE - Pb_W * dT
        pct_tot, pct_m = 100 * dE / Ebar, 100 * y / Em
        Pst = dE / dT if dT else float('inf')
        amp_total = Ebar / Em
        amp_slope = 1 - Pb_W / Pst
        effects[name] = dict(
            dE_J=dE, dT_s=dT, u_dE_J=math.sqrt(vE), u_dT_s=math.sqrt(vT), cov=c,
            dE_mJ_per_loop=1000 * dE / ITERS, dEm_mJ_per_loop=1000 * y / ITERS,
            pct_total=pct_tot, pct_marginal=pct_m,
            frozen_total_mJ=fact['nang_luong_TONG_moi_vong'][js]['gia_tri'], frozen_marg_mJ=fact['nang_luong_BIEN_moi_vong'][js]['gia_tri'],
            frozen_total_pct=fact['nang_luong_TONG_moi_vong'][js]['phan_tram_so_voi_trung_binh'],
            frozen_marg_pct=fact['nang_luong_BIEN_moi_vong'][js]['phan_tram_so_voi_trung_binh'],
            P_star_W=Pst, amp_total_over_marg=amp_total, amp_slope_factor=amp_slope,
            amp_predicted=amp_total * amp_slope, amp_observed=pct_m / pct_tot,
            u_y_J={n: u_y(Pb_W, ub, dT, vE, vT, c) for n, ub in ub_set.items() if ub},
            z_total=dE / math.sqrt(vE),
            z_marg={n: y / u_y(Pb_W, ub, dT, vE, vT, c) for n, ub in ub_set.items() if ub},
            common_baseline_term_J={n: abs(dT) * ub for n, ub in ub_set.items() if ub},
            percfg_baseline_term_J={n: Tbar * math.sqrt(2) * ub for n, ub in ub_set.items() if ub},
            delta_star_W=y / Tbar,
        )
    # Sensitivity of the warm-up marginal effect to a config-specific baseline
    tj_w = np.mean([summary['WP']['tj_start_C'], summary['WS']['tj_start_C']])
    tj_c = np.mean([summary['CP']['tj_start_C'], summary['CS']['tj_start_C']])
    slope = base['6_hoi_quy_P_theo_tj']['do_doc_mW_per_C'] * 1e-3
    d_tj = float(tj_w - tj_c)
    delta_reg = slope * d_tj
    e = effects['warmup']
    Tbar = np.mean([summary[n]['T_win_s'] for n in keys])
    y0 = e['dE_J'] - Pb_W * e['dT_s']
    sens = dict(delta_tj_C=d_tj, slope_W_per_C=slope, slope_r=base['6_hoi_quy_P_theo_tj']['r'],
                delta_from_regression_W=delta_reg, delta_star_W=e['delta_star_W'],
                ratio_regression_over_threshold=delta_reg / e['delta_star_W'],
                y_after_J=y0 - delta_reg * Tbar, pct_after=100 * (y0 - delta_reg * Tbar) / (np.mean([summary[n]['E_J'] for n in keys]) - Pb_W * Tbar),
                caveat='BASELINE_48H_REPORT 3.3: the regression has 4 power levels, 3 C range, r 0.65; it is not a device coefficient. Sensitivity only.')

    # Window quantisation
    all_T = np.concatenate([cells[k][:, 1] for k in keys.values()])
    dts = np.round(np.sort(np.unique(np.round(all_T, 0))), 0)
    resid = []
    for k in keys.values():
        a = cells[k]
        b = np.polyfit(a[:, 1], a[:, 0], 1)
        resid.append(dict(cell=k[0] + '_' + k[1], slope_W=float(b[0]), sd_E=float(a[:, 0].std(ddof=1)), sd_resid=float((a[:, 0] - np.polyval(b, a[:, 1])).std(ddof=2))))
    quant = dict(distinct_T_win_rounded_s=dts.tolist(), T_win_minus_t_work_mean_s=float(np.mean(np.concatenate([cells[k][:, 1] - cells[k][:, 2] for k in keys.values()]))), per_cell=resid)

    # Bootstrap on T05 + baseline draw, >= 5 seeds. Frequency of sign reversal per pair.
    boot = []
    for rec in pairs:
        ka, kb = keys[rec['slower']], keys[rec['faster']]
        row = dict(pair=rec['slower'] + '>' + rec['faster'])
        for ub_name, ub in ub_set.items():
            if ub is None:
                continue
            freq = []
            for s in seeds:
                rng = np.random.default_rng([s, sum(ord(c) for c in row['pair']), int(ub * 1e6)])
                B = 20000
                ia = rng.integers(0, len(cells[ka]), (B, len(cells[ka])))
                ib = rng.integers(0, len(cells[kb]), (B, len(cells[kb])))
                dE = cells[ka][ia, 0].mean(axis=1) - cells[kb][ib, 0].mean(axis=1)
                dT = cells[ka][ia, 1].mean(axis=1) - cells[kb][ib, 1].mean(axis=1)
                pb = Pb_W + ub * rng.standard_normal(B)
                freq.append(float(np.mean((dE - pb * dT) * dE < 0)))
            row[ub_name] = dict(mean=float(np.mean(freq)), lo=min(freq), hi=max(freq))
        boot.append(row)

    syn = synthetic(seeds, args.draws)
    payload = dict(
        source=dict(runs=str(RUNS.relative_to(ROOT)), baseline=str(BASE.relative_to(ROOT)), P_b_W=Pb_W, seeds=seeds, draws=args.draws, k=K),
        u_b_set_W=ub_set, cells=summary, pairs=pairs,
        n_pairs=len(pairs), n_same_sign=sum(p['same_sign'] for p in pairs),
        n_eligible=sum(p['eligible_physical_reversal'] for p in pairs), n_reversal=sum(p['reversal_at_Pb'] for p in pairs),
        min_P_star_W=min(p['P_star_W'] for p in pairs if p['same_sign']), max_Pbar_W=max(s['Pbar_W'] for s in summary.values()),
        effects=effects, sensitivity_per_config=sens, window_quantisation=quant, bootstrap=boot, synthetic=syn,
    )
    OUT.write_text(json.dumps(payload, indent=1), encoding='utf-8')
    print(json.dumps({k: payload[k] for k in ('n_pairs', 'n_same_sign', 'n_eligible', 'n_reversal', 'min_P_star_W', 'max_Pbar_W', 'sensitivity_per_config', 'window_quantisation')}, indent=1)[:2500])
    print(json.dumps(effects, indent=1)[:3000])
    print('synthetic', sum(r['within_2se'] for r in syn['rows']), '/', len(syn['rows']))
    print(json.dumps(boot, indent=0)[:1200])


if __name__ == '__main__':
    main()
