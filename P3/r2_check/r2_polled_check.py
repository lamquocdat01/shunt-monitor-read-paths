#!/usr/bin/env python3
"""R2 check of the 'polled logger' statement (Sec. 3.2): does Eq.(2) with Tr:=Tpoll and
kappa_eff = Tc/Tpoll (a PERIODIC comb) describe a logger that reads the latest finished
conversion every Tpoll?  Units: Tr = 1, Tc = 0.5.  Usage: --seed 22"""
import argparse, json, numpy as np
from r2_eq23_check import G, var_eq2

def alpha_polled(theta, phi, Tp, kappa, P, w, n):
    end = (n - 1) * P + w
    j = np.arange(-3, int(np.ceil((end + 3) / Tp)) + 3)
    tp = phi[:, None] + j[None, :] * Tp                    # poll instants
    k = np.floor(tp - theta[:, None] - kappa)              # latest window finished before poll
    s = theta[:, None] + k                                 # its start
    q = (G(s + kappa, P, w, n) - G(s, P, w, n)).sum(axis=1) / kappa * Tp
    return q / (n * w) - 1.0

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=22); a = ap.parse_args()
    rng = np.random.default_rng(a.seed); kappa = 0.5; Tr_ms = 133.287; res = []
    for Tp_ms in [155.0, 500.0, 1000.0]:
        Tp = Tp_ms / Tr_ms
        for (P, wf, n) in [(1.0, 0.7, 20), (1.0, 0.7, 60), (1.9, 0.5, 30), (2.37, 0.3, 40), (Tp, 0.7, 20), (0.731, 0.4, 60)]:
            w = wf * P; M = 40000
            th = rng.uniform(0, 1, M); ph = rng.uniform(0, Tp, M)
            al = alpha_polled(th, ph, Tp, kappa, P, w, n)
            # naive periodic-comb law: rescale time by Tp
            v_naive = float(var_eq2(kappa / Tp, P / Tp, w / Tp, n, Q=100000))
            res.append(dict(Tpoll_ms=Tp_ms, kappa_eff=kappa / Tp, P_over_Tr=P, w_over_P=wf, n=n,
                            mean=float(al.mean()), sd_sim=float(al.std()), sd_naive_eq2=float(np.sqrt(v_naive)),
                            ratio=float(al.std() / np.sqrt(v_naive)) if v_naive > 0 else None))
    json.dump(dict(seed=a.seed, rows=res), open("r2_polled_output.json", "w"), indent=1)
    for r in res: print(r)
