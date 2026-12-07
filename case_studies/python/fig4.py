import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from common import fpl, RES
import nsclc_lik as L
plt.rcParams['font.family'] = ['Liberation Sans', 'DejaVu Sans']
p = np.load(RES / 'nsclc_par.npy'); H = np.load(RES / 'nsclc_H.npy'); C = np.linalg.inv(-H)
sim = np.load(RES / 'nsclc_sim.npy')
def curve(par, x):
    th = par[:4].copy(); th[3] = np.exp(th[3]); return fpl(x, th)
xs = np.linspace(0.1, 100, 500)
f = curve(p, xs)
G = np.array([(curve(p + e, xs) - curve(p - e, xs)) / 2e-6 for e in np.eye(5) * 1e-6]).T
se = np.sqrt(np.einsum('ij,jk,ik->i', G, C, G))
lo, hi = f - 1.96 * se, f + 1.96 * se
np.savez(RES / 'nsclc_band.npz', x=xs, f=f, lo=lo, hi=hi)
d = L.d.copy(); d['x'] = np.maximum(0.5 * (d.start + d.end), 0.11); d['prec'] = 1 / d['sd']
d = d[(d['mean'] >= 0) & (d['mean'] <= 5)]
cols = {"Checkmate 017": "#E41A1C", "Checkmate 057": "#377EB8", "JAVELIN Lung 200": "#4DAF4A",
        "Keynote 189": "#984EA3", "OAK": "#FF7F00", "POPLAR": "#A65628"}
pmin, pmax = d.prec.min(), d.prec.max()
def size_mm(v): return 1 + 5 * np.sqrt((v - pmin) / (pmax - pmin))
PT = 72.27 / 25.4
fig = plt.figure(figsize=(9, 5.5), dpi=150)
ax = fig.add_axes([0.075, 0.12, 0.68, 0.80])
ax.set_facecolor('white')
for s in ax.spines.values(): s.set_visible(False)
ax.grid(True, which='major', color='#EBEBEB', lw=1.0); ax.grid(True, which='minor', color='#EBEBEB', lw=0.5)
ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticks([12.5, 37.5, 62.5, 87.5], minor=True)
ax.set_yticks(range(6)); ax.set_yticks(np.arange(0.5, 5, 1), minor=True)
ax.tick_params(which='both', length=0, labelsize=11, colors='#4D4D4D')
ax.set_xticklabels([f'{t}%' for t in [0, 25, 50, 75, 100]])
ax.set_xlim(-5, 105); ax.set_ylim(-0.25, 5.25); ax.set_axisbelow(True)
ys = sim[:, 1]; m = (ys >= 0) & (ys <= 5)
ax.scatter(sim[m, 0], ys[m], s=(1.5 * PT + 0.5 * PT) ** 2, c='#999999', alpha=0.35, lw=0, zorder=2)
band = ax.fill_between(xs, np.clip(lo, -0.25, 5.25), np.clip(hi, -0.25, 5.25), color='red', alpha=0.15, lw=0, zorder=3)
ax.plot(xs, f, color='red', lw=1.2 * PT * 0.75 * 1.6, zorder=4, solid_capstyle='butt')
for _, r in d.iterrows():
    ax.scatter(r.x, r['mean'], s=((size_mm(r.prec) + 0.5) * PT) ** 2, color=cols[r.trial], alpha=0.9, lw=0, zorder=5)
ax.text(98, 0.15, 'Note: gray dots are simulated data\nfor illustration purposes only', ha='right', va='bottom',
        fontsize=9, style='italic', color='#666666', zorder=6)
ax.set_xlabel('PD-L1 Expression Level (%)', fontsize=13); ax.set_ylabel('Difference in RMST (months)', fontsize=13)
fig.text(0.075, 0.955, 'NSCLC: RMST Difference by PD-L1 Expression (TSIA, Beta-distributed PD-L1)', fontsize=12, fontweight='bold')
# legends
lax = fig.add_axes([0.77, 0.12, 0.22, 0.80]); lax.axis('off')
lax.text(0.0, 0.93, '1/se', fontsize=13, va='center')
for k, v in enumerate([0.05, 0.10, 0.15]):
    yy = 0.85 - k * 0.065
    lax.scatter(0.08, yy, s=((size_mm(v) + 0.5) * PT) ** 2, color='black', alpha=0.9, lw=0, clip_on=False)
    lax.text(0.2, yy, f'{v:.2f}', fontsize=11, va='center')
lax.text(0.0, 0.6, 'Trial', fontsize=13, va='center')
for k, (n, c) in enumerate(cols.items()):
    yy = 0.53 - k * 0.07
    lax.scatter(0.08, yy, s=((1.5 + 0.5) * PT * 1.6) ** 2, color=c, lw=0, clip_on=False)
    lax.text(0.2, yy, n, fontsize=11, va='center')
lax.text(0.0, 0.03, '', fontsize=1)
lax.add_patch(plt.Rectangle((0.0, 0.08), 0.16, 0.04, color='red', alpha=0.15, lw=0, transform=lax.transAxes, clip_on=False))
lax.plot([0.0, 0.16], [0.10, 0.10], color='red', lw=2.2, transform=lax.transAxes, clip_on=False)
lax.text(0.2, 0.10, 'Fitted curve\nwith 95% CI', fontsize=10, va='center')
lax.set_xlim(0, 1); lax.set_ylim(0, 1)
fig.savefig(RES / 'Figure4_NSCLC_band.png', dpi=150); fig.savefig(RES / 'Figure4_NSCLC_band.pdf')
print('band min/max', lo.min(), hi.max())
for x in [0.1, 1, 10, 50, 100]:
    i = np.argmin(abs(xs - x)); print(x, round(xs[i], 2), round(f[i], 2), round(lo[i], 2), round(hi[i], 2))
