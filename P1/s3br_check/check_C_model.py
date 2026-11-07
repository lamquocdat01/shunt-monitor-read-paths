"""S3b-R part C: MEASUREMENT_MODEL_22_v2 §2 -- dimensions of every term, gain cancellation in alpha (not in E_m),
and whether merging delta_alias and delta_VI into one jointly-simulated term loses covariance.
Usage: python check_C_model.py --seed 22
Writes out_C.txt.
"""
import argparse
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


class Q:
    """Minimal unit tracker: value with SI exponents (V, A, s, ohm, K)."""
    def __init__(self, v, **u):
        self.v = v
        self.u = {k: u.get(k, 0) for k in ('V', 'A', 's', 'ohm')}

    def _same(self, o):
        return self.u == o.u

    def __add__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        if not self._same(o):
            raise ValueError(f'dimension mismatch in +: {self.u} vs {o.u}')
        return Q(self.v + o.v, **self.u)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        if not self._same(o):
            raise ValueError(f'dimension mismatch in -: {self.u} vs {o.u}')
        return Q(self.v - o.v, **self.u)

    def __rsub__(self, o):
        return Q(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.v * o.v, **{k: self.u[k] + o.u[k] for k in self.u})

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.v / o.v, **{k: self.u[k] - o.u[k] for k in self.u})

    def __rtruediv__(self, o):
        return Q(o) / self

    def __repr__(self):
        return f'{self.v:.6g} {self.u}'


def E_m_model(Von, dVg, Tr, dclk, Vsh, Vsh_off, dq, dIg, Rsh, gT, dAV, dEsw):
    """MODEL_v2 §2 equation, written literally."""
    s = Q(0.0, V=1)
    for k in range(len(Vsh)):
        s = s + (Vsh[k] - Vsh_off + dq[k])
    return Von * (1 + dVg) * Tr * (1 + dclk) * s * (1 + dIg) / (Rsh * (1 + gT)) * (1 - dAV) - dEsw


def alpha_I(Tr, Ihat, I_off, I_plat, t_on):
    s = sum((i - I_off for i in Ihat), Q(0.0, A=1))
    return Tr * s / ((I_plat - I_off) * t_on) - 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=22)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    say('[C.1] dimensions of MODEL_v2 §2, equation (E1)')
    J = {'V': 1, 'A': 1, 's': 1, 'ohm': 0}
    Vsh = [Q(v, V=1) for v in (2.0e-3, 2.1e-3, 1.9e-3)]
    try:
        # R_sh carried as V/A so that V/R_sh reduces to A
        E = E_m_model(Q(5.0, V=1), 0.001, Q(0.1362, s=1), 1e-5, Vsh, Q(0.1e-3, V=1), [Q(0.0, V=1)] * 3, 0.002, Q(0.1, V=1, A=-1), 0.001, 0.01, Q(1e-6, V=1, A=1, s=1))
        say(f'  E_m evaluates to {E}; units == J (V*A*s)? {E.u == J}')
    except ValueError as ex:
        say(f'  FAIL: {ex}')
    say('  every delta (dV_g, dI_g, g_T, d_clk, d_AV) is dimensionless and enters multiplicatively; dsh_q in V; dE_sw in J: consistent')
    # wrong form of v1 for contrast
    try:
        bad = Q(5.0, V=1) + 0.001
        say(f'  (v1 form V + dV_g would be: {bad})')
    except ValueError as ex:
        say(f'  v1 form "V + dV_g" rejected by the unit tracker: {ex}')

    say('\n[C.2] gain cancels in alpha_I, not in E_m (numerical perturbation)')
    # build a plateau and a train from the same shunt-voltage scale
    Rsh, gT, dIg = 0.1, 0.001, 0.002
    scale = (1 + dIg) / (Rsh * (1 + gT))
    Vsh_plat, Vsh_off = 20e-3, 0.1e-3
    Vsh_train = [Vsh_off + (Vsh_plat - Vsh_off) * f for f in (0.3, 0.2, 0.25, 0.25)]
    Tr, t_on = 0.1362, 0.1362 * 0.25 * 4
    def alpha(scale):
        I = [Q(v * scale, A=1) for v in Vsh_train]
        return alpha_I(Q(Tr, s=1), I, Q(Vsh_off * scale, A=1), Q(Vsh_plat * scale, A=1), Q(t_on, s=1)).v
    def Em(scale):
        return 5.0 * Tr * sum(v - Vsh_off for v in Vsh_train) * scale
    for name, sc2 in [('R_sh +5 %', (1 + dIg) / (Rsh * 1.05 * (1 + gT))), ('dI_g +1 %', (1 + dIg + 0.01) / (Rsh * (1 + gT))), ('g_T +2 %', (1 + dIg) / (Rsh * (1 + gT + 0.02)))]:
        say(f'  {name:<10}: alpha {alpha(scale):+.6f} -> {alpha(sc2):+.6f} (change {alpha(sc2) - alpha(scale):+.1e}); E_m {Em(scale):.6f} -> {Em(sc2):.6f} (change {Em(sc2) / Em(scale) - 1:+.3%})')
    say('  conclusion: scale terms cancel exactly in alpha_I (same monitor, same temperature) and NOT in E_m -- v2 statement confirmed; v1 claim was wrong')

    say('\n[C.3] delta_alias and delta_VI from the same phase: variance of the product vs sum of variances')
    # toy: V sags by s_V (relative) while the load is on; the bus channel samples V at the window start, the shunt channel
    # is the boxcar over the window. Energy per window from V(t_k)*I_k vs true integral of V*I. Same phase U for both.
    w, Tc, Tr = 34.05, 68.1, 136.2
    N = 441
    P = Tr / (1 - 0.5 / N)   # K = 0.5 beat, so the N-window mean never vanishes
    n = 100000
    U = rng.uniform(0, P, n)
    k = np.arange(N)
    t = U[:, None] + k[None, :] * Tr
    f = C.f_win(t, w, P, Tc)              # boxcar duty seen in window k (shunt channel)
    on_at_start = (np.mod(t, P) < w).astype(float)  # bus channel samples at window start (toy time-skew model)
    sV = 0.05
    D = w / P
    I_est = f.mean(axis=1)                 # Model-1 estimate of D
    d_alias = I_est / D - 1
    # V*I product with V sampled at start: V_k = 1 - sV*on_at_start; true average of V*I over the pulse = (1 - sV)*D
    VI_est = (f * (1 - sV * on_at_start)).mean(axis=1)
    d_prod = VI_est / ((1 - sV) * D) - 1
    d_VI = (1 + d_prod) / (1 + d_alias) - 1
    say(f'  toy (x=0.5, D=0.25, K=0.5, V sag {sV:.0%}): sd(d_alias)={d_alias.std():.4f}, sd(d_VI)={d_VI.std():.4f}, corr={np.corrcoef(d_alias, d_VI)[0, 1]:+.3f}')
    say(f'  sd of the joint term d_AV = (1+d_alias)(1+d_VI)-1 : {d_prod.std():.4f}   vs   sqrt(sd_a^2 + sd_VI^2) = {np.hypot(d_alias.std(), d_VI.std()):.4f}')
    say('  conclusion: one jointly simulated term keeps the covariance; adding the two variances would not. MODEL_v2 keeps one term d_AV, so nothing is lost PROVIDED d_AV is simulated jointly (the text says so, but gives no formula/procedure)')
    (HERE / 'out_C.txt').write_text('\n'.join(LOG) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
