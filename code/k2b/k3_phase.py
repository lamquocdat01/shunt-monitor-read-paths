"""k3_phase.py — K3 (hồi cứu, chỉ thiết kế): α(φ) thật so với α công thức tại từng pha, trên bản ghi thô K2."""
import json, os, sys
import numpy as np
sys.path.insert(0, 'code/k2'); import k2_lib as L
kern = json.load(open('P2/k2/char_k2.json', encoding='utf-8'))['step']['kernel']
out = []
for cfg in ('locked_D0.25', 'locked_D0.50', 'unlocked_D0.25', 'unlocked_D0.50'):
    for T in (0.783, 0.86, 0.95, 1.0011, 1.12, 1.31):
        R, S, G = [], [], []
        for i in range(1, 11):
            f = 'P2/k2/grid_data/k2_%s_r%02d' % (cfg, i)
            r = L.load_run(f + '.npz'); on, off = L.load_edges(f + '_edges.csv'); t, I = r['t'], r['I']
            A, B = on[0] - 3, off[-1] + 3
            bm = ((t > on[0] - 8.5) & (t < on[0] - 3.5)) | ((t > off[-1] + 3.5) & (t < off[-1] + 6.5)); Ib = I[bm].mean()
            m = (t >= A) & (t <= B); qf = np.trapz(I[m] - Ib, t[m]); q0 = np.sum(off - on)
            for u in (np.arange(24) + .5) / 24:
                tk = np.arange(on[0] - 3 + u * T, B, T)
                R.append(T * np.sum(L.value_at(t, I, tk) - Ib) / qf - 1); S.append(T * L.filtered_pulses(tk, on, off, kern).sum() / q0 - 1); G.append(i)
        R, S, G = map(np.array, (R, S, G))
        bias = np.array([(R - S)[G == g].mean() for g in np.unique(G)])
        c, s = np.corrcoef(S, R)[0, 1], np.polyfit(S, R, 1)[0]
        out.append(dict(cfg=cfg, T=T, sd_law=S.std(), sd_real=R.std(), r=c, slope=s, sd_resid=(R - S).std(), run_bias_sd=bias.std(ddof=1), bias=bias.mean()))
        print('%-15s T %.4f law %.4f real %.4f r %.3f slope %.3f resid %.4f runbias sd %.4f mean %.4f' % tuple(out[-1].values()))
json.dump(out, open('P2/k2b/k3_phase.json', 'w'), indent=1, default=float)
