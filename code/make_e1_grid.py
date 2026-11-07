#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_e1_grid.py -- Topic 22 / P1 Viec 4. DRAFT E1 grid + machine hours + load temperature.

This is a DRAFT for PREREG P2, not frozen. Tc and Tr below are nominal; P2 measures Tr from the CNVR
timestamps first (datasheet SBOS448G: 12-bit conversion 532 us typical, 586 us maximum, so Tc may be up to
10 % above 68.10 ms) and only then recomputes the locked and detuned gaps.

Writes P1/E1_GRID_DRAFT.csv and P1/e1_grid_summary.json. No RNG in this script.
"""
import csv
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t1_model as tm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
TC, TR = 68.10, 136.20                      # ms, nominal
MIN_GAP_MS, MAX_GAP_MS, MAX_W_MS = 1.0, 2000.0, 300.0     # pulse_fw-1.2
RUNS = 30                                   # CP0 s.2
OFF_S, PLAT_S, TRAIN_S = 30.0, 30.0, 60.0   # b2_ratio_protocol.py defaults
OVERHEAD = 1.15                             # same assumption as P0/DATA_RIG_INVENTORY.md, not measured
N_WIN = int(round(TRAIN_S * 1e3 / TR))      # windows in a train
X_GRID = [0.048, 0.2, 0.35, 0.5, 0.7, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 300.0 / TC]
D_GRID = [0.05, 0.10, 0.25]
LOCK_PAIRS = [(0.5, 0.25), (0.2, 0.10), (1.0, 0.25)]   # locked cell that gets a detuned partner


def nearest_rational(rho, bmax=8):
    fr = Fraction(rho).limit_denominator(bmax)
    return fr.numerator, fr.denominator, abs(rho - fr.numerator / fr.denominator)


def predict(w, P, n_pulse):
    D = w / P
    var = tm.var_m1(w, P, TC, TR, N_WIN)
    S_ms = (n_pulse - 1) * P + w
    return dict(sd_alpha_per_run=math.sqrt(max(var, 0.0)) / D,
                edge_alpha_MWIN=tm.edge_alpha(w, P, n_pulse, TC) if S_ms > 2 * TC else float('nan'),
                worst_rel_any_phase=tm.worst_rel_train(w, TC, TR),
                vi_bias_at_2pct_sag=tm.vi_bias(w, P, TC, 0.02))


def row(point_id, role, x, D_nom, gap_ms):
    w = round(x * TC, 3)
    gap_us = int(math.ceil(gap_ms * 1e3 - 1e-6))
    P = w + gap_us * 1e-3
    D = w / P
    rho = TR / P
    a, b, err = nearest_rational(rho)
    locked = a > 0 and err * b * N_WIN < 0.5
    feasible = (MIN_GAP_MS <= gap_us * 1e-3 <= MAX_GAP_MS) and w <= MAX_W_MS and 100 * w / P <= 25.0
    n_pulse = max(1, int(round(TRAIN_S * 1e3 / P)))
    pred = predict(w, P, n_pulse) if feasible else {}
    return dict(point_id=point_id, role=role, w_ms=w, x_w_over_Tc=round(w / TC, 4), D_pct=round(100 * D_nom, 3), D_actual_pct=round(100 * D, 4),
                gap_us=gap_us, P_ms=round(P, 4), rho_Tr_over_P=round(rho, 5), nearest_a=a, nearest_b=b,
                locked_nominal=int(bool(locked and not role.startswith('detuned'))), n_pulse=n_pulse, N_windows=N_WIN, runs=RUNS,
                feasible=int(feasible), **{k: round(v, 5) for k, v in pred.items()})


def thermal():
    """First-order model. R_th and tau of the 5 W resistor are NOT known: BOM gives no value, so a bracket is shown."""
    V, Rshunt, Rref, Rds, TCR_PPM = 5.06, 0.1, 1.0, 0.022, 50.0
    # 5.06 V: TANG1_PAUSE (d); chain: RIG_REBUILD_CHECKLIST s.2.0 (R_ref in the load path); TCR limit: BOM item 1
    out = []
    for cfg, RL_total, n_res in (('1 x 10 ohm (0.44 A work point, TANG1 stage1b)', 10.0, 1), ('3 x 10 ohm in series (0.16 A, s.2.0d)', 30.0, 3)):
        I = V / (RL_total + Rshunt + Rref + Rds)
        P_each = I ** 2 * RL_total / n_res
        for D in (0.05, 0.10, 0.25):
            for Rth in (20.0, 40.0, 60.0):
                for tau in (30.0, 120.0, 300.0):
                    # periodic steady state of off 30 s, plateau 30 s, train 60 s at D * P
                    T, dt = 0.0, 0.1
                    seq = [(OFF_S, 0.0), (PLAT_S, P_each), (TRAIN_S, D * P_each)]
                    plat, train, hi = [], [], 0.0
                    for cyc in range(60):
                        plat, train, hi = [], [], 0.0
                        for (dur, pw) in seq:
                            for _ in range(int(dur / dt)):
                                T += dt / tau * (Rth * pw - T)
                                hi = max(hi, T)
                                if pw == P_each:
                                    plat.append(T)
                                elif pw > 0:
                                    train.append(T)
                    dT = float(np.mean(plat) - np.mean(train))
                    out.append(dict(config=cfg, I_A=round(I, 4), P_each_on_W=round(P_each, 3), P_each_avg_at_D_W=round(D * P_each, 3), D=D, Rth_C_per_W=Rth, tau_s=tau,
                                    T_rise_max_C=round(hi, 2), T_plat_minus_T_train_C=round(dT, 2),
                                    alpha_bias_from_TCR_pct=round(100 * TCR_PPM * 1e-6 * dT, 4)))
    return out


def main():
    rows = []
    for D in D_GRID:
        for x in X_GRID:
            w = x * TC
            gap = w * (1 - D) / D
            pid = 'x%.3f_D%02d' % (x, round(100 * D))
            rows.append(row(pid, 'main', x, D, gap))
    for x, D in LOCK_PAIRS:
        w = x * TC
        P0 = w / D
        a, b, _ = nearest_rational(TR / P0)
        # detune so that N b delta = 1: harmonics m = b, 2b, ... complete a whole beat inside the train
        rho1 = a / b - 1.0 / (N_WIN * b)
        P1 = TR / rho1
        rows.append(row('x%.3f_D%02d_det' % (x, round(100 * D)), 'detuned partner', x, D, P1 - round(w, 3)))
    with open(ROOT / 'P1' / 'E1_GRID_DRAFT.csv', 'w', newline='', encoding='utf-8') as f:
        keys = ['point_id', 'role', 'w_ms', 'x_w_over_Tc', 'D_pct', 'D_actual_pct', 'gap_us', 'P_ms', 'rho_Tr_over_P', 'nearest_a', 'nearest_b', 'locked_nominal',
                'n_pulse', 'N_windows', 'runs', 'feasible', 'sd_alpha_per_run', 'edge_alpha_MWIN', 'worst_rel_any_phase', 'vi_bias_at_2pct_sag']
        wr = csv.DictWriter(f, keys, restval='')
        wr.writeheader()
        wr.writerows(rows)
    feas = [r for r in rows if r['feasible']]
    run_s = (OFF_S + PLAT_S + TRAIN_S) * OVERHEAD
    th = thermal()
    summary = dict(
        draft=True, Tc_ms=TC, Tr_ms=TR, N_windows=N_WIN, runs_per_point=RUNS, overhead=OVERHEAD, run_s=run_s,
        points_total=len(rows), points_feasible=len(feas), points_infeasible=[r['point_id'] for r in rows if not r['feasible']],
        points_main=sum(r['role'] == 'main' for r in feas), points_detuned=sum(r['role'] != 'main' for r in feas),
        points_locked_nominal=sum(r['locked_nominal'] for r in feas),
        machine_hours=len(feas) * RUNS * run_s / 3600, nights_8h=math.ceil(len(feas) * RUNS * run_s / 3600 / 8),
        p0_estimate_hours=35.6,
        limit_w_at_D={('%g' % D): min(MAX_W_MS, MAX_GAP_MS * D / (1 - D)) for D in D_GRID},
        x_in_dense_band=sum(0.2 <= x <= 3.0 for x in X_GRID),
        max_sd_alpha=max(r['sd_alpha_per_run'] for r in feas), max_abs_edge_alpha=max(abs(r['edge_alpha_MWIN']) for r in feas if r['edge_alpha_MWIN'] == r['edge_alpha_MWIN']),
        max_abs_vi_bias_at_2pct=max(abs(r['vi_bias_at_2pct_sag']) for r in feas),
        thermal=th,
        thermal_worst_1x10=max((t for t in th if t['config'].startswith('1 x')), key=lambda t: t['T_rise_max_C']),
        thermal_mid_1x10=[t for t in th if t['config'].startswith('1 x') and t['Rth_C_per_W'] == 40.0 and t['tau_s'] == 120.0 and t['D'] == 0.25][0],
        thermal_worst_3x10=max((t for t in th if t['config'].startswith('3 x')), key=lambda t: t['T_rise_max_C']),
        thermal_max_alpha_bias_1x10_pct=max(t['alpha_bias_from_TCR_pct'] for t in th if t['config'].startswith('1 x')),
    )
    (ROOT / 'P1' / 'e1_grid_summary.json').write_text(json.dumps(summary, indent=1), encoding='utf-8')
    print(json.dumps({k: v for k, v in summary.items() if k != 'thermal'}, indent=1))
    for r in rows:
        print(r['point_id'], r['w_ms'], r['D_actual_pct'], r['gap_us'], 'rho', r['rho_Tr_over_P'], '%d/%d' % (r['nearest_a'], r['nearest_b']), 'lock', r['locked_nominal'], 'n', r['n_pulse'], 'feas', r['feasible'],
              r.get('sd_alpha_per_run'), r.get('edge_alpha_MWIN'), r.get('worst_rel_any_phase'), r.get('vi_bias_at_2pct_sag'))


if __name__ == '__main__':
    main()
