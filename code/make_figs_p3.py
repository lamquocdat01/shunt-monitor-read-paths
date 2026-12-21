"""P3 figures for the manuscript. Data only from P2/numbers_*.json and P2/K1_GRID.csv. Writes PDF into
submission_package/latex/ (C8b: the paper uses exactly these files)."""
import json, sys, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch
ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else '.').resolve()
OUT = ROOT / 'submission_package/latex'
J = lambda p: json.load(open(ROOT / p, encoding='utf-8'))
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'legend.fontsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'pdf.fonttype': 42})
FLOOR = 0.0025
C1, C2, C3 = '#1b6ca8', '#d1495b', '#5a8a3a'

# ---------- Fig 1: rig block diagram (a) and observation timeline (b)
fig = plt.figure(figsize=(7.0, 3.4))
ax = fig.add_axes([0.0, 0.50, 1.0, 0.50]); ax.set_xlim(0, 100); ax.set_ylim(0, 30); ax.axis('off')
def box(x, y, w, h, t):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4', fc='#f3f3f3', ec='k', lw=0.8))
    ax.text(x + w / 2, y + h / 2, t, ha='center', va='center', fontsize=7)
box(1, 14, 15, 11, 'USB supply 5 V\n$R_{src}$ = 4.7 Ω (meas.)\n2200 µF')
box(23, 14, 15, 11, 'INA219\n$R_{shunt}$ = 0.1 Ω\nshunt + bus ADC')
box(45, 14, 17, 11, 'Reference load\nresistor + IRLZ44N\n(gate: GPIO)')
box(23, 0.5, 15, 8, 'ESP32-S3\nfw 1.2 (timer)')
box(66, 0.5, 15, 8, 'Host PC\nlogging, analysis')
for x0, x1, y in ((16.4, 22.6, 19.5), (38.4, 44.6, 19.5)):
    ax.annotate('', (x1, y), (x0, y), arrowprops=dict(arrowstyle='->', lw=0.9))
ax.annotate('', (30.5, 13.6), (30.5, 9), arrowprops=dict(arrowstyle='<->', lw=0.8)); ax.text(31.3, 11, 'I²C (config, data)', fontsize=6.5)
ax.annotate('', (53.5, 13.6), (36, 6), arrowprops=dict(arrowstyle='->', lw=0.8, connectionstyle='arc3,rad=-0.2')); ax.text(42, 9.5, 'gate (pulse train)', fontsize=6.5)
ax.annotate('', (65.6, 4.5), (38.4, 4.5), arrowprops=dict(arrowstyle='<->', lw=0.8)); ax.text(47, 1.2, 'USB serial', fontsize=6.5)
ax.text(85, 20, 'Reported: charge of the pulse train\nindicated by the monitor, as relative\ndeviation $\\alpha$ from $\\Delta I\\,n\\,w$', fontsize=6.5, ha='center', va='center')
ax.text(0.5, 28.5, '(a)', fontsize=8, weight='bold')
ax2 = fig.add_axes([0.19, 0.12, 0.79, 0.36])
P, w, n = 3.3, 1.1, 5
t = np.linspace(0, 12, 4000)
load = ((t % P) < w) & (t < n * P)
ax2.fill_between(t, 3.2, 3.2 + 0.7 * load, step='pre', color='#888', lw=0)
ax2.text(-0.15, 3.55, 'load', ha='right', va='center', fontsize=7)
ax2.annotate('', (P, 4.1), (0, 4.1), arrowprops=dict(arrowstyle='<->', lw=0.6)); ax2.text(P / 2, 4.2, '$P$', ha='center', fontsize=7)
ax2.annotate('', (P + w, 4.1), (P, 4.1), arrowprops=dict(arrowstyle='<->', lw=0.6)); ax2.text(P + w / 2, 4.2, '$w$', ha='center', fontsize=7)
for row, (kap, lab, col) in enumerate(((0.2, 'κ ≈ 0.2 (0x3FEF)', C2), (0.5, 'κ = 0.5 (0x3FFF)', C1), (0.9987, 'κ ≈ 1 (0x387F)', C3))):
    Tr = 1.25; y = 2.35 - row * 0.95
    for k in range(int(12 / Tr) + 1):
        ax2.add_patch(Rectangle((k * Tr, y), kap * Tr, 0.5, fc=col, ec='none', alpha=0.85))
    ax2.text(-0.15, y + 0.25, lab, ha='right', va='center', fontsize=7)
ax2.annotate('', (1.25 * 0.5, 1.30), (0, 1.30), arrowprops=dict(arrowstyle='<->', lw=0.6)); ax2.text(0.31, 1.33, '$T_c$', ha='center', va='bottom', fontsize=6.5)
ax2.annotate('', (2.5, 1.30), (1.25, 1.30), arrowprops=dict(arrowstyle='<->', lw=0.6)); ax2.text(1.875, 1.33, '$T_r$', ha='center', va='bottom', fontsize=6.5)
ax2.set_xlim(-0.05, 12); ax2.set_ylim(0.3, 4.7); ax2.set_yticks([]); ax2.set_xlabel('time (schematic)')
for s in ('left', 'right', 'top'):
    ax2.spines[s].set_visible(False)
ax2.text(-2.9, 4.5, '(b)', fontsize=8, weight='bold')
fig.savefig(OUT / 'fig1_rig_timeline.pdf'); plt.close(fig)

# ---------- Fig 2: SD_obs vs SD_pred, E1 (39 cells) and K0 (140 combinations)
e1 = J('P2/numbers_e1.json')['cells']; k0 = J('P2/numbers_k0.json')
fig, ax = plt.subplots(figsize=(3.5, 3.1))
x = np.array([v['sd_pred'] for v in k0['combos']]); y = np.array([v['sd_obs'] for v in k0['combos']]); ib = np.array([v['in_band'] for v in k0['combos']])
ax.scatter(x[ib], y[ib], s=9, marker='s', facecolor='none', edgecolor=C3, lw=0.6, label='K0 (polled logger), in band')
ax.scatter(x[~ib], y[~ib], s=12, marker='s', color=C3, label='K0, out of band')
x = np.array([v['sd_pred'] for v in e1.values()]); y = np.array([v['sd_obs'] for v in e1.values()]); ps = np.array([v['PASS'] for v in e1.values()])
ax.scatter(x[ps], y[ps], s=14, facecolor='none', edgecolor=C1, lw=0.8, label='E1, in band')
ax.scatter(x[~ps], y[~ps], s=16, marker='x', color=C2, lw=1.0, label='E1, out of band')
lim = [8e-5, 4]
ax.plot(lim, lim, 'k-', lw=0.6); ax.axvspan(lim[0], FLOOR, color='0.88', zorder=0)
ax.text(1.1e-4, 1.5, 'below validity\nfloor (0.25 %)', fontsize=6.5, va='top')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel('predicted SD of $\\alpha$ (Model 2 + budget)'); ax.set_ylabel('observed SD of $\\alpha$')
ax.legend(loc='lower right', frameon=False, handletextpad=0.3)
fig.tight_layout(); fig.savefig(OUT / 'fig2_sd_obs_pred.pdf'); plt.close(fig)

# ---------- Fig 3: K1, SD by beat class for three kappa
k1 = J('P2/numbers_k1.json'); grid = {r['point_id']: r for r in csv.DictReader(open(ROOT / 'P2/K1_GRID.csv', encoding='utf-8'))}
fig, ax = plt.subplots(figsize=(3.5, 2.9))
cls = ['L', 'M', 'U']; off = {'0x3FEF': -0.18, '0x3FFF': 0.0, '0x387F': 0.18}
lab = {'0x3FEF': 'κ = %.3f' % k1['kappa']['0x3FEF'][0], '0x3FFF': 'κ = 0.5', '0x387F': 'κ = %.4f' % k1['kappa']['0x387F'][0]}
col = {'0x3FEF': C2, '0x3FFF': C1, '0x387F': C3}
for cfg in off:
    xs, yo, yp, lo, hi = [], [], [], [], []
    for i, cl in enumerate(cls):
        c = k1['cells']['k1_%s_%s' % (cfg[2:], cl)]
        xs.append(i + off[cfg]); yo.append(c['sd_obs']); yp.append(c['sd_pred']); lo.append(c['lo'] * c['sd_pred']); hi.append(c['hi'] * c['sd_pred'])
    yp, lo, hi = map(np.array, (yp, lo, hi))
    ax.errorbar(xs, yp, yerr=[yp - lo, hi - yp], fmt='_', color=col[cfg], ms=9, lw=0.8, capsize=2)
    ax.plot(xs, yo, 'o', color=col[cfg], ms=4, label=lab[cfg])
ax.axhspan(1e-4, FLOOR, color='0.88', zorder=0)
ax.set_yscale('log'); ax.set_ylim(2e-4, 1.2); ax.set_xticks(range(3))
ax.set_xticklabels(['locked\n(K ≈ 0)', 'half beat\n(K ≈ 0.5)', 'unlocked\n(K ≥ 8 at κ ≤ 0.5)'])
ax.set_ylabel('SD of $\\alpha$'); ax.legend(loc='upper right', frameon=False, title='dots: observed; bars: MC band', title_fontsize=6.5)
fig.tight_layout(); fig.savefig(OUT / 'fig3_k1_sd_kappa.pdf'); plt.close(fig)
print('figs ok')
