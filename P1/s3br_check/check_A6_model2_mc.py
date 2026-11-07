"""S3b-R A.6: direct MC of the E1 estimator (Model 2, r_n from common.r_n_sim) at grid cells where Model 1 and Model 2 differ.
Usage: python check_A6_model2_mc.py --seed 22 --n-seeds 3 --draws 50000
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_r as R  # noqa: E402
from common_r import C  # noqa: E402

HERE = Path(__file__).resolve().parent
LOG = []


def say(s=''):
    print(s)
    LOG.append(s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=22)
    ap.add_argument('--n-seeds', type=int, default=3)
    ap.add_argument('--draws', type=int, default=50000)
    a = ap.parse_args()
    grid = {r['point_id']: r for r in csv.DictReader(open(HERE.parent / 'E1_GRID_v2.csv', encoding='utf-8'))}
    cells = ['main_x1.000_D05', 'main_x0.200_D05', 'main_x1.500_D05', 'null_x0.35_D05', 'null_x0.70_D10', 'kband_x0.50_D25_K1.00', 'multi_x0.50_D25_K7', 'main_x0.500_D25']
    say(f'A.6 Model 2 (E1 estimator) by direct MC, {a.draws} draws x {a.n_seeds} seeds; n = floor(60 s / P)')
    say('  cell                     n    sd_pred(csv)=M1   M2 Fourier   M2 MC (3 seeds)              z   M2/M1   accept_lo..hi (csv)')
    N = R.N_WIN
    for c in cells:
        g = grid[c]
        w, P = float(g['w_ms']), float(g['P_ms'])
        n = int(np.floor(60000.0 / P))
        sdF = np.sqrt(C.RV_n_fourier(w, P, R.TC_MS, R.TR_MS, n, Q=20000))
        sds = []
        for s in range(a.n_seeds):
            rng = np.random.default_rng(a.seed + s)
            r = C.r_n_sim(rng, w, P, R.TC_MS, R.TR_MS, n, a.draws)
            sds.append(r.std(ddof=1))
        sds = np.array(sds)
        se = max(sds.mean(), 1e-12) / np.sqrt(2 * (a.draws - 1)) / np.sqrt(a.n_seeds)
        z = (sds.mean() - sdF) / se if sdF > 0 else float('nan')
        m1 = float(g['sd_pred'])
        say(f'  {c:<24} {n:4d}   {m1:.6f}          {sdF:.6f}     {np.array2string(sds, precision=6)}   {z:+.2f}   {sdF / m1 if m1 > 0 else float("inf"):.3f}   [{g["accept_lo"]}; {g["accept_hi"]}]')
    say('  z compares MC with the Model-2 Fourier form; M2/M1 is the ratio of the E1-estimator SD to the SD used for sd_pred in E1_GRID_v2.csv')
    (HERE / 'out_A6_model2.txt').write_text('\n'.join(LOG) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
