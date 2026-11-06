import numpy as np, pandas as pd, json, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.special import logit
from common import fpl, RES
from lit_data import D
plt.rcParams['font.family'] = ['Liberation Sans', 'DejaVu Sans']
res = json.load(open(RES / 'res_lit.json'))
d = D[D.role.isin(['core', 'new', 'new_rw'])].copy()
d['p'] = d.responders / d.n; d['est'] = logit(d.p); d['se'] = np.sqrt(1 / d.responders + 1 / (d.n - d.responders)); d['x'] = (d.start + d.end) / 2
studies = list(dict.fromkeys(d.study))
pal = ['#E41A1C', '#377EB8', '#4DAF4A', '#FF7F00', '#B8A000', '#984EA3', '#A65628', '#17BECF', '#F781BF', '#666666']
cols = dict(zip(studies, pal)); mk = {'RCT': 'o', 'phase 1': 's', 'real-world': 'D'}
prec = 1 / d.se; pmin, pmax = prec.min(), prec.max(); PT = 72.27 / 25.4
xs = np.r_[np.exp(np.linspace(np.log(0.001), np.log(0.01), 100)), np.linspace(0.01, 1, 1500)]
def curve(q): return fpl(xs, [q[0], q[1], np.exp(q[2]), np.exp(q[3])])
band = np.load(RES / 'band_lit_C_all_main.npy')
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(16, 6), dpi=150, gridspec_kw=dict(width_ratios=[1.35, 1]))
for a in (ax, ax2):
    for s in a.spines.values(): s.set_visible(False)
    a.grid(True, color='#EBEBEB'); a.set_axisbelow(True); a.tick_params(length=0, labelsize=10.5, colors='#4D4D4D')
    a.set_xlim(-4, 104); a.set_xticks([0, 25, 50, 75, 100]); a.set_xticklabels(['0%', '25%', '50%', '75%', '100%'])
    a.set_xlabel('PD-L1 Tumor Proportion Score (%)', fontsize=12)
ax.set_ylim(-3, 1.2); ax.set_ylabel('Log-Odds of ORR', fontsize=12)
ax.fill_between(band[:, 0] * 100, band[:, 2], band[:, 3], color='red', alpha=0.15, lw=0)
ax.plot(xs * 100, curve(res['C_all_main']['q']), color='red', lw=2.6)
for i, r in d.iterrows():
    s = ((2 + 5 * np.sqrt((prec[i] - pmin) / (pmax - pmin))) * PT) ** 2
    ax.scatter(r.x, r.est, s=s, marker=mk[r.design], color=cols[r.study], alpha=0.85, lw=0, zorder=5)
ax.set_title('Anti-PD-(L)1 monotherapy: 10 studies, 21 PD-L1 intervals', fontsize=12, fontweight='bold', loc='left')
h = [Line2D([], [], marker=mk[d[d.study == s].design.iloc[0]], ls='', color=cols[s], ms=8, label=s) for s in studies]
h += [Line2D([], [], color='red', lw=2.6, label='Fitted curve (MLE)'), Patch(color='red', alpha=0.15, label='95% profile-likelihood band'),
      Line2D([], [], marker='o', ls='', color='gray', label='RCT'), Line2D([], [], marker='s', ls='', color='gray', label='Phase 1'), Line2D([], [], marker='D', ls='', color='gray', label='Real-world')]
ax.legend(handles=h, loc='upper left', fontsize=8.5, frameon=False, ncol=2)
# sensitivity panel (probability scale)
from scipy.special import expit
lab = {'A_core_RCT_monotherapy': 'A: 5 RCTs in current data', 'B_core_plus_new_trials': 'B: + EMPOWER-Lung 1, KEYNOTE-001 (trials only)',
       'C_all_main': 'C: + real-world cohorts (main)', 'D_all_Ricciuti_instead_of_Aguilar': 'D: C with Ricciuti 2024 instead of Aguilar 2019',
       'E_all_plus_KN042_China': 'E: C + KEYNOTE-042 China'}
sty = {'A_core_RCT_monotherapy': ('#1B4F9C', '--'), 'B_core_plus_new_trials': ('#2CA02C', '-.'), 'C_all_main': ('red', '-'),
       'D_all_Ricciuti_instead_of_Aguilar': ('#FF7F00', ':'), 'E_all_plus_KN042_China': ('#7F7F7F', (0, (5, 1, 1, 1)))}
ax2.fill_between(band[:, 0] * 100, expit(band[:, 2]), expit(band[:, 3]), color='red', alpha=0.12, lw=0)
for k, v in lab.items():
    ax2.plot(xs * 100, expit(curve(res[k]['q'])), color=sty[k][0], ls=sty[k][1], lw=2.2 if k == 'C_all_main' else 1.6, label=v)
ax2.set_ylim(0, 0.8); ax2.set_ylabel('Objective Response Rate', fontsize=12)
ax2.set_title('Sensitivity of the fitted curve to the data used', fontsize=12, fontweight='bold', loc='left')
ax2.legend(loc='upper left', fontsize=9, frameon=False)
fig.tight_layout(); fig.savefig(RES / 'Figure5_literature.png', dpi=150); fig.savefig(RES / 'Figure5_literature.pdf')
