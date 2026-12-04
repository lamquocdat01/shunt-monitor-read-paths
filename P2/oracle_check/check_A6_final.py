"""P2A Viec 5.5 (04-12-2026): copy of P1/s3br_check/check_A6_model2_mc.py, comparison AT THE SAME n, P (Amendment 01-P1c).
Oracle = S3b-R code (common_r / C.r_n_sim, read-only import) run at the measured Tr (Tc = Tr/2) and the locked n, w, P of the
final grid; compared with the grid's sd_pred_M2. Acceptance |oracle/grid - 1| <= 2 %.
Usage: python P2/oracle_check/check_A6_final.py --grid P2/E1_GRID_SHORT10.csv --tr-ms 133.28733 [--seed 22 --n-seeds 3 --draws 50000]"""
import argparse, csv, sys, json
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'P1' / 's3br_check'))
import common_r as R  # noqa: E402
from common_r import C  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument('--grid', required=True); ap.add_argument('--tr-ms', type=float, required=True)
ap.add_argument('--seed', type=int, default=22); ap.add_argument('--n-seeds', type=int, default=3); ap.add_argument('--draws', type=int, default=50000)
a = ap.parse_args()
TR, TC = a.tr_ms, a.tr_ms / 2
grid = {r['point_id']: r for r in csv.DictReader(open(ROOT / a.grid, encoding='utf-8'))}
cells = ['main_x1.000_D05', 'main_x0.200_D05', 'main_x1.500_D05', 'null_x0.35_D05', 'null_x0.70_D10', 'kband_x0.50_D25_K1.00',
         'multi_x0.50_D25_K7', 'main_x0.500_D25'] + [k for k in grid if '_pair_n' in k]
out, lines = [], []
for c in cells:
    if c not in grid:
        lines.append('%-34s MISSING in grid' % c); continue
    g = grid[c]; w, P, n = float(g['w_ms']), float(g['P_ms']), int(g['n_pulses'])
    sds = np.array([C.r_n_sim(np.random.default_rng(a.seed + s), w, P, TC, TR, n, a.draws).std(ddof=1) for s in range(a.n_seeds)])
    sdF = float(np.sqrt(max(C.RV_n_fourier(w, P, TC, TR, n, Q=20000), 0.0)))
    gm2 = float(g['sd_pred_M2'])
    tiny = gm2 < 1e-4 and sds.mean() < 1e-4
    ratio = float(sds.mean() / gm2) if gm2 > 0 else float('nan')
    ok = bool(tiny or abs(ratio - 1) <= 0.02)
    out.append(dict(cell=c, n=n, w_ms=w, P_ms=P, grid_sd_M2=gm2, oracle_mc=sds.tolist(), oracle_fourier=sdF, ratio=ratio, both_zero=tiny, pass_=ok))
    lines.append('%-34s n=%4d grid M2 %.6f  oracle MC %s  Fourier %.6f  ratio %.4f  %s' % (c, n, gm2, np.array2string(sds, precision=6), sdF, ratio, 'PASS' if ok else 'FAIL'))
txt = '\n'.join(['A.6 final: Tr = %.5f ms, Tc = Tr/2, grid %s, %d draws x %d seeds' % (TR, a.grid, a.draws, a.n_seeds)] + lines)
print(txt)
tag = Path(a.grid).stem
(Path(__file__).parent / ('out_A6_%s.txt' % tag)).write_text(txt + '\n', encoding='utf-8')
(Path(__file__).parent / ('out_A6_%s.json' % tag)).write_text(json.dumps(out, indent=1, default=lambda o: o.item()), encoding='utf-8')
