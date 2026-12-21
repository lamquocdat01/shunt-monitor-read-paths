"""hn_k2_posthoc.py: Topic 22, K2, written AFTER the K2 outcome. Does not change the outcome.
Part A = registered secondary, descriptive (PREREG_K2_22 sec. 6). Part B = HN, post hoc diagnosis of log_unlocked_D0.50.
B1: fit alpha_log = a + b cos(2 pi q th/T) + c sin(...) for q = 1..8, th = first edge modulo the tick grid.
B2: no fit to alpha: SD_log from the Fourier amplitudes of the raw register waveform at q/T (Eq. 2 with the measured
    waveform in place of H * rectangle): alpha = 2 Re sum_q Y(q/T) / Y(0), theta uniform -> SD = sqrt(2 sum |Y(q/T)|^2)/Y(0).
Usage: python code/k2/hn_k2_posthoc.py   -> P2/k2/hn_k2_posthoc.json"""
import csv, json, os, sys
import numpy as np
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k2_lib as L
R = list(csv.DictReader(open('P2/k2_runs.csv', encoding='utf-8')))
num = json.load(open('P2/numbers_k2.json', encoding='utf-8'))
PW = json.load(open('P2/k2/power_k2.json', encoding='utf-8'))
T = PW['T_log']; Q = np.arange(1, 9)
out = dict(label='HN / post hoc; outcome unchanged', cells={}, waveform={})
for c in num['cells']:
    rr = [r for r in R if r['cfg'] == c['cfg']]
    g = lambda k: np.array([float(r[k]) for r in rr])
    o, s = g('alpha_' + c['path']), g('alpha_%s_sim' % c['path'])
    out['cells'][c['cell']] = dict(corr=float(np.corrcoef(o, s)[0, 1]), sd_sim=float(s.std(ddof=1)),
        sd_resid=float((o - s).std(ddof=1)), sigma_floor=c['sigma_floor'], mean=float(o.mean()),
        mean_z=float(o.mean() / (o.std(ddof=1) / len(o) ** .5)), sd_over_model1=c['ratio_indep'])
for cfg in PW['configs']:
    rr = [r for r in R if r['cfg'] == cfg['cfg']]; n = cfg['n']
    al = np.array([float(r['alpha_log']) for r in rr]); th = []; Y = []; jit = []; wid = []
    for r in rr:
        b = 'P2/k2/grid_data/' + r['label']
        on, off = L.load_edges(b + '_edges.csv'); d = L.load_run(b + '.npz')
        th.append(on[0] % T); wid.append(np.mean(off - on)); jit.append(np.std(np.diff(on)))
        m = (d['t'] >= on[0] - 3) & (d['t'] <= off[-1] + 3); t = d['t'][m]; y = d['I'][m] - float(r['Ib'])
        y0 = np.trapz(y, t)
        Y.append([abs(np.trapz(y * np.exp(-2j * np.pi * q * (t - on[0]) / T), t)) / y0 for q in Q])
    th = np.array(th); Y = np.array(Y)
    fit = {}
    for q in Q:
        X = np.c_[np.ones(len(al)), np.cos(2 * np.pi * q * th / T), np.sin(2 * np.pi * q * th / T)]
        res = al - X @ np.linalg.lstsq(X, al, rcond=None)[0]
        r2 = 1 - res @ res / ((al - al.mean()) @ (al - al.mean())); dof = len(al) - 3
        F = (r2 / 2) / ((1 - r2) / dof)
        fit[int(q)] = dict(R2=float(r2), p=float(stats.f.sf(F, 2, dof)), sd_resid=float(np.sqrt(res @ res / dof)))
    H = np.sqrt(L.H2(Q / T, PW['kernel'])) * abs(np.sinc(Q * cfg['w'] / T)) * abs(L.delta_n(Q * cfg['P'] / T, n))
    out['waveform'][cfg['cfg']] = dict(ks_phase_p=float(stats.kstest(th / T, 'uniform').pvalue), harm_fit=fit,
        Y_measured=np.median(Y, 0).tolist(), Y_law=H.tolist(),
        sd_from_waveform=float(np.sqrt(np.mean(2 * (Y ** 2).sum(1)))), sd_obs=float(al.std(ddof=1)),
        theta_frac=(th / T).tolist(), alpha_log=al.tolist(),
        width_edges=float(np.mean(wid)), width_nominal=cfg['w'], period_jitter=float(np.max(jit)))
json.dump(out, open('P2/k2/hn_k2_posthoc.json', 'w', encoding='utf-8'), indent=1)
for k, v in out['cells'].items(): print(k, {a: round(b, 5) for a, b in v.items()})
for k, v in out['waveform'].items():
    print(k, 'KSp %.3f sd_wave %.5f sd_obs %.5f w_edges %.5f/%.5f jit %.1e' % tuple(v[a] for a in ('ks_phase_p', 'sd_from_waveform', 'sd_obs', 'width_edges', 'width_nominal', 'period_jitter')))
    print('  Ymeas', np.round(v['Y_measured'], 5)); print('  Ylaw ', np.round(v['Y_law'], 5))
    print('  R2', {q: (round(f['R2'], 3), '%.1e' % f['p'], round(f['sd_resid'], 5)) for q, f in v['harm_fit'].items()})
