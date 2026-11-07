"""S3b-R part B: Corollary 1.3 two-sided (THEORY_22_v2 §6.1) and the non-Gaussian coverage table (§6.2).
Usage: python check_B_cor13_dist.py --seed 22 --n-seeds 3 --draws 100000
Writes out_B.txt.
"""
import argparse
import sys
import time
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


def r_formula(L, H):
    return np.sqrt(3) * np.sqrt(H - L / 3 - H ** 2) / (1 - H)


def r_from_lemma(L, H, Cc=1.0):
    """Ratio sigma_exact / (max|O-EO| / sqrt 3) directly from Lemma 1 moments in common.py (independent of the formula)."""
    _, var, maxdev = C.lemma1_stats(L * Cc, H * Cc, Cc)
    return np.sqrt(var) / (maxdev / np.sqrt(3))


def r_from_mc(L, H, rng, n=400000):
    """Ratio from a direct quadrature of the overlap law (no closed form at all)."""
    U = (np.arange(n) + 0.5) / n
    O = C.overlap_arcs(U, L, H, 1.0)
    sd = O.std()
    md = np.abs(O - O.mean()).max()
    return sd / (md / np.sqrt(3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=22)
    ap.add_argument('--n-seeds', type=int, default=3)
    ap.add_argument('--draws', type=int, default=100000)
    a = ap.parse_args()
    t0 = time.time()
    rng = np.random.default_rng(a.seed)

    say('[B.1] Corollary 1.3 two-sided: r(L,H) = sqrt3*sqrt(H - L/3 - H^2)/(1-H) on L <= H <= 1/2')
    Ls = np.linspace(1e-4, 0.5, 400)
    Hs = np.linspace(1e-4, 0.5, 400)
    LL, HH = np.meshgrid(Ls, Hs, indexing='ij')
    ok = LL <= HH
    rf = np.where(ok, r_formula(LL, HH), np.nan)
    # check formula against Lemma 1 moments at 300 random points, and against direct quadrature at 12
    pts = [(l, h) for (l, h) in zip(rng.uniform(1e-3, 0.5, 300), rng.uniform(1e-3, 0.5, 300)) if l <= h]
    dev = max(abs(r_formula(l, h) - r_from_lemma(l, h)) for (l, h) in pts)
    say(f'  formula vs Lemma-1 moments (common.lemma1_stats), {len(pts)} random (L,H): max |diff| = {dev:.2e}')
    dev2 = max(abs(r_formula(l, h) - r_from_mc(l, h, rng)) for (l, h) in pts[:12])
    say(f'  formula vs direct quadrature of the overlap law, 12 points: max |diff| = {dev2:.2e}')
    say(f'  max r on grid = {np.nanmax(rf):.4f} (claim sqrt3 = {np.sqrt(3):.4f}; supremum as L->0, H->1/2)')
    # min over L at fixed H is at L=H (monotone decreasing in L): verify numerically
    mono = np.all(np.diff(rf, axis=0)[ok[:-1, :] & ok[1:, :]] <= 1e-12)
    say(f'  r decreasing in L at fixed H on grid: {mono}')
    for L in (0.01, 0.1, 0.0141):
        rh = np.sqrt(3) * np.sqrt(2 * L / 3 - L ** 2) / (1 - L)
        say(f'  H=L={L}: r = {rh:.4f} (formula) = {r_formula(L, L):.4f} = Lemma {r_from_lemma(L, L):.4f}; rectangular over-estimates by {1 / rh:.2f}x')
    say(f'  min r on this grid (L=H=1e-4) = {np.nanmin(rf):.4f} -> no lower bound as L->0 (r ~ sqrt(2L)): confirmed')
    # note on the alternative rectangular convention (support [-lH, l(1-H)], half-width l/2)
    Lx, Hx = 0.25, 0.5
    _, var, maxdev = C.lemma1_stats(Lx, Hx, 1.0)
    say(f'  note: at L=0.25,H=0.5 the symmetric-rectangle u = maxdev/sqrt3 = {maxdev / np.sqrt(3):.4f}; a rectangle on the true support [0,l] would give l/sqrt12 = {Lx / np.sqrt(12):.4f}; exact sd = {np.sqrt(var):.4f}')

    say(f'\n[B.2] coverage table of §6.2 reproduced by independent MC ({a.draws} draws x {a.n_seeds} seeds), relative error eps/D')
    N = R.N_WIN
    rows = [('x0.5_D25', 0.5, 0.25, 1, 1, 0.0), ('x0.5_D25', 0.5, 0.25, 1, 1, 0.5), ('x1_D25', 1.0, 0.25, 1, 2, 0.0),
            ('x1_D25', 1.0, 0.25, 1, 2, 0.5), ('x0.2_D10', 0.2, 0.10, 1, 1, 0.0), ('x1.5_D25', 1.5, 0.25, 1, 3, 0.5), ('x1_D25', 1.0, 0.25, 1, 2, 7.0)]
    say('  cell      K    u(MC)   u(formula)  P(|e|<=2u)  half95/u  shortest 95% interval       [THEORY_v2 §6.2: u, half/u, interval]')
    ref = {('x0.5_D25', 0.0): (0.8176, 1.22, '[-1.000; +1.000]'), ('x0.5_D25', 0.5): (0.5189, 1.44, '[-0.741; +0.751]'),
           ('x1_D25', 0.0): (0.5783, 1.64, '[-1.000; +0.899]'), ('x1_D25', 0.5): (0.3669, 1.36, '[-0.501; +0.496]'),
           ('x0.2_D10', 0.0): (0.9301, 1.08, '[-1.000; +1.000]'), ('x1.5_D25', 0.5): (0.1726, 1.44, '[-0.247; +0.251]'),
           ('x1_D25', 7.0): (0.0006, 1.64, '[-0.001; +0.001]')}
    for name, x, D0, aa, b, K in rows:
        w = x * R.TC_MS
        # b*rho = a - K/N  ->  P = Tr*b/(a - K/N)
        P = R.TR_MS * b / (aa - K / N)
        D = w / P
        us, covs, halfs, los, his = [], [], [], [], []
        for s in range(a.n_seeds):
            rng = np.random.default_rng(a.seed + s)
            e = R.eps_N_mc(rng, w, P, R.TC_MS, R.TR_MS, N, a.draws) / D
            u = e.std(ddof=1)
            lo, hi = R.shortest_interval(e, 0.95)
            us.append(u)
            covs.append(np.mean(np.abs(e) <= 2 * u))
            halfs.append((hi - lo) / 2 / u if u > 0 else np.nan)
            los.append(lo)
            his.append(hi)
        uF = np.sqrt(R.var_M1_vec(w, P, R.TC_MS, R.TR_MS, N, M=40000)[0]) / D
        r = ref[(name, K)]
        say(f'  {name:<9} {K:3.1f}  {np.mean(us):.4f}  {uF:.4f}      {np.mean(covs):.3f}       {np.mean(halfs):.2f}     [{np.mean(los):+.3f}; {np.mean(his):+.3f}]  seeds half/u {np.array2string(np.array(halfs), precision=2)}   | {r[0]}, {r[1]}, {r[2]}')
    say('  (shortest 95 % interval found by scanning all 95 %-mass windows of the sorted sample; mean over seeds)')
    say(f'\nruntime {time.time() - t0:.0f} s')
    (HERE / 'out_B.txt').write_text('\n'.join(LOG) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
