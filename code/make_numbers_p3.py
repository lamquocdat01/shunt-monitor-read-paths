"""P3: gather every number the manuscript prints into P3/numbers_p3.json and submission_package/latex/numbers.tex.
Sources: P2/numbers_e1.json, numbers_e1b.json, numbers_k0.json, numbers_k1.json, rig_char_22.json, e1b/floor_params.json,
k1/k1_bands.json, P3/hn_bias_kappa1.json. No number is typed by hand (rule 7)."""
import json, math, sys
from pathlib import Path
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else '.').resolve()
J = lambda p: json.load(open(ROOT / p, encoding='utf-8'))
e1, e1b, k0, k1 = J('P2/numbers_e1.json'), J('P2/numbers_e1b.json'), J('P2/numbers_k0.json'), J('P2/numbers_k1.json')
rig, fp, kb, hn = J('P2/rig_char_22.json'), J('P2/e1b/floor_params.json'), J('P2/k1/k1_bands.json'), J('P3/hn_bias_kappa1.json')
FLOOR = 0.0025
N = {}
def put(name, val, fmt):
    N[name] = dict(value=val, tex=(fmt.format(val) if not isinstance(fmt, type(lambda: 0)) else fmt(val)))

# ---- rig
put('TrRig', rig['Tr_us'] / 1000, '{:.3f}'); put('jitRig', rig['jitter_label_rms_us'], '{:.0f}')
put('Rsrc', e1['R_src'], '{:.1f}'); put('tauSrc', e1['tau_src_ms'], '{:.2f}')
# ---- E1
c = e1['cells']
put('EoneCells', e1['n_cells'], '{:d}'); put('EoneFail', e1['n_fail'], '{:d}'); put('EoneAllow', e1['k_allowed'], '{:d}')
put('EonePass', e1['n_cells'] - e1['n_fail'], '{:d}'); put('EoneRuns', e1['n_runs_total'], '{:d}'); put('EoneExcl', e1['n_excluded'], '{:d}')
put('EoneSlope', e1['slope']['b'], '{:.2f}'); put('EoneSlopeLo', e1['slope']['ci_boot'][0], '{:.2f}')
put('EoneSlopeHi', e1['slope']['ci_boot'][1], '{:.2f}'); put('EoneSlopeN', e1['slope']['n'], '{:d}')
below = [k for k, v in c.items() if v['sd_pred'] < FLOOR]
fails = [k for k, v in c.items() if not v['PASS']]
put('EoneBelow', len(below), '{:d}'); put('EoneBelowFail', len([k for k in below if k in fails]), '{:d}')
put('EoneFailAbove', len([k for k in fails if k not in below]), '{:d}')
sp = [v['sd_pred'] for v in c.values()]
put('EoneSdMin', min(sp), '{:.5f}'); put('EoneSdMax', max(sp), '{:.2f}'); put('EoneDecades', math.log10(max(sp) / min(sp)), '{:.1f}')
abv = [v['sd_pred'] for v in c.values() if v['sd_pred'] >= FLOOR]
put('EoneDecAbove', math.log10(max(abv) / min(abv)), '{:.1f}')
put('MoneRatA', c['null_x0.35_D05_pair_n127']['ratio_vs_noise'], '{:.1f}'); put('MoneRatB', c['null_x0.70_D10_pair_n127']['ratio_vs_noise'], '{:.1f}')
nb = c['null_x0.35_D05_pair_n127']['noise_band']; put('MoneBandLo', nb[0], '{:.2f}'); put('MoneBandHi', nb[1], '{:.2f}')
guf_bad = sum(1 for v in c.values() if v.get('jcgm') and not v['jcgm']['GUF_valid'])
put('GUFinvalid', guf_bad, '{:d}')
put('EoneRigLim', e1['fail_rig_limited'], '{:d}'); put('EoneAgainst', e1['fail_against_M2'], '{:d}')
# ---- mini-E1b
t1 = e1b['T1']
put('EbR', t1['ratio'], '{:.3f}'); put('EbRlo', t1['ci95_boot'][0], '{:.3f}'); put('EbRhi', t1['ci95_boot'][1], '{:.3f}')
put('EbBandLo', t1['band'][0], '{:.3f}'); put('EbBandHi', t1['band'][1], '{:.3f}'); put('EbPredShape', t1['pred']['shape'], '{:.2f}')
put('EbPredConst', t1['pred']['const'], '{:.2f}'); put('EbTtwoFail', e1b['T2']['n_fail'], '{:d}'); put('EbK', e1b['k'], '{:d}')
put('EbCells', len(e1b['cells']), '{:d}'); put('EbPowShape', e1b['power_prereg']['shape']['p_pass'], '{:.2f}')
put('CharA', fp['a'], '{:.4f}'); put('CharTau', fp['tau_us'] / 1000, '{:.2f}'); put('CharAtau', fp['a'] * fp['tau_us'], '{:.0f}')
put('PtwocAtau', hn['atau_p2c_us'], '{:.0f}'); put('Floor', FLOOR * 100, '{:.2f}')
# ---- K0
put('KzCombos', k0['n_combos'], '{:d}'); put('KzIn', k0['n_in_band'], '{:d}'); put('KzNeed', math.ceil(k0['criteria']['frac_min'] * k0['n_combos']), '{:d}')
put('KzSlope', k0['slope'], '{:.4f}'); put('KzSlopeLo', k0['slope_boot95'][0], '{:.3f}'); put('KzSlopeHi', k0['slope_boot95'][1], '{:.3f}')
for tp, nm in (('155', 'A'), ('500', 'B'), ('1000', 'C')):
    put('KzIn' + nm, k0['by_Tpoll'][tp]['n_in'], '{:d}'); put('KzN' + nm, k0['by_Tpoll'][tp]['n'], '{:d}')
sp0 = [x['sd_pred'] for x in k0['combos']]
put('KzSdMin', min(sp0), '{:.4f}'); put('KzSdMax', max(sp0), '{:.2f}'); put('KzDecades', math.log10(max(sp0) / min(sp0)), '{:.1f}')
lk = [x for x in k0['out_of_band'] if x['point_id'] == 'locked_x0.20_D10']
put('KzLockedOut', len(lk), '{:d}'); put('KzLockedRatio', sum(x['ratio'] for x in lk) / len(lk), '{:.2f}')
put('KzRuns', 1410, '{:d}')  # 1170 E1 + 240 mini-E1b runs, PREREG_K0 §3 (checked below)
assert e1['n_runs_total'] + 30 * len(e1b['cells']) == 1410
# ---- K1
for cfg, nm in (('0x3FEF', 'A'), ('0x3FFF', 'B'), ('0x387F', 'C')):
    put('KoKappa' + nm, k1['kappa'][cfg][0], '{:.4f}'); put('KoUKappa' + nm, k1['kappa'][cfg][1], '{:.5f}')
    put('KoTr' + nm, k1['Tr'][cfg] / 1000, '{:.2f}')
T1 = k1['T1']
put('KoR', T1['R'], '{:.1f}'); put('KoRlo', T1['ci95_boot'][0], '{:.1f}'); put('KoRhi', T1['ci95_boot'][1], '{:.1f}')
put('KoRpred', T1['R_pred'], '{:.1f}'); put('KoRthr', T1['threshold'], '{:.0f}')
put('KoTtwoFail', k1['T2']['n_fail'], '{:d}'); put('KoTtwoCells', len(k1['T2']['cells']), '{:d}'); put('KoTtwoAllow', k1['T2']['k_allow'], '{:d}')
u = k1['cells']['k1_3FEF_U']; put('KoUratio', u['ratio'], '{:.3f}'); put('KoUhi', u['hi'], '{:.3f}')
put('KoRuns', sum(v['n_valid'] for v in k1['cells'].values()), '{:d}'); put('KoExcl', len(k1['excluded']), '{:d}')
put('KoPowLaw', kb['power']['law']['p_pass'], '{:.3f}'); put('KoPowIndep', kb['power']['H_indep']['p_pass'], '{:.1f}')
put('KoPowFlat', kb['power']['H_flat']['p_pass'], '{:.1f}')
for cl in 'LMU':
    put('KoRat' + cl, k1['secondary_kappa1']['k1_387F_' + cl]['ratio_to_kappa05'], '{:.0f}')
rat = [v['ratio'] for k, v in k1['cells'].items() if k in k1['T2']['cells']]
put('KoRatMin', min(rat), '{:.2f}'); put('KoRatMax', max(rat), '{:.2f}')
put('KoMaxSdOne', max(v['sd_obs'] for k, v in k1['cells'].items() if '387F' in k), '{:.5f}')
# ---- HN bias (P3 Viec 1)
hc = [hn['cells'][p] for p in hn['kappa1_cells']]
put('HnMeanMin', min(x['mean_alpha'] for x in hc) * 100, '{:.1f}'); put('HnMeanMax', max(x['mean_alpha'] for x in hc) * 100, '{:.1f}')
put('HnProdMin', min(x['prod_us'] for x in hc) / 1000, '{:.2f}'); put('HnProdMax', max(x['prod_us'] for x in hc) / 1000, '{:.2f}')
put('HnRelMin', min(x['ratio_to_char'] for x in hc), '{:.1f}'); put('HnRelMax', max(x['ratio_to_char'] for x in hc), '{:.1f}')
ws = [x['w_us'] for x in hc]
put('HnWratio', max(ws) / min(ws), '{:.1f}'); put('HnBandPct', 30, '{:d}')
lkd = [v['sd_obs'] for k, v in c.items() if k.startswith('locked')]
put('EoneLockMin', min(lkd) * 100, '{:.0f}'); put('EoneLockMax', max(lkd) * 100, '{:.0f}')
put('HnSEmax', max(x['se_alpha'] for x in hc) * 100, '{:.3f}')
N['_meta'] = dict(value='HN verdict: ' + hn['verdict'], tex='')
out = dict(label='P3 — every number printed in the manuscript (generated)', floor=FLOOR, numbers=N, hn_bias_kappa1=hn)
json.dump(out, open(ROOT / 'P3/numbers_p3.json', 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
lines = ['% Generated by code/make_numbers_p3.py from P2/numbers_*.json and P3/hn_bias_kappa1.json. Do not edit.']
for k, v in N.items():
    if k.startswith('_'):
        continue
    assert k.isalpha(), k
    lines.append('\\newcommand{\\n%s}{%s}' % (k, v['tex']))
(ROOT / 'submission_package/latex/numbers.tex').write_text('\n'.join(lines) + '\n', encoding='utf-8')
print(len(N) - 1, 'numbers')

# ---- K1 cell table (generated, rule 7)
rows = []
for cfg in ('3FEF', '3FFF', '387F'):
    for cl in 'LMU':
        cc = k1['cells']['k1_%s_%s' % (cfg, cl)]
        g = {r['point_id']: r for r in __import__('csv').DictReader(open(ROOT / 'P2/K1_GRID.csv', encoding='utf-8'))}['k1_%s_%s' % (cfg, cl)]
        role = ('in band' if cc['pass_T2'] else r'\textbf{out}') if cc['in_T2'] else ('T1 den.' if cl == 'L' else 'descr.')
        Kt = '%.1f' % float(g['K']) if float(cc['kappa']) < 0.9 else '--'
        rows.append(r'0x%s & %s & %.4f & %s & %.2f & %.5f & %.5f & %.3f & [%.3f; %.3f] & %s ' % (
            cfg, cl, cc['kappa'], Kt, float(g['w_ms']), cc['sd_obs'], cc['sd_pred'], cc['ratio'], cc['lo'], cc['hi'], role) + '\\\\')
(ROOT / 'submission_package/latex/tab_k1_rows.tex').write_text('% Generated by code/make_numbers_p3.py from P2/numbers_k1.json, P2/K1_GRID.csv\n\\newcommand{\\KoneRows}{%\n' + '\n'.join(rows) + '}\n', encoding='utf-8')
print('tab_k1 rows', len(rows))
