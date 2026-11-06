import numpy as np, pandas as pd, json, warnings, sys
warnings.filterwarnings('ignore')
from scipy.special import expit
from scipy.stats import binom
from scipy.optimize import minimize
from common import sample_beta_trunc, fpl, RES
from lit_data import D
M = 500
D['X'] = [np.log(sample_beta_trunc(int(n), M, a / 100, b / 100, 1.0)) for n, a, b in zip(D.n, D.start, D.end)]
BND = [(-5, 5), (-5, 5), (np.log(0.05), np.log(1e4)), (np.log(0.001), 0)]
S = [[1, -1.9, np.log(3), np.log(0.8)], [0.5, -1.9, np.log(10), np.log(0.7)], [2, -1.9, np.log(2), np.log(0.95)],
     [0, -1.8, np.log(5), np.log(0.5)], [1.5, -2, np.log(1), np.log(0.3)], [0.3, -1.7, np.log(2), np.log(0.6)]]
def make_ll(d):
    K, N, X = d.responders.values, d.n.values, list(d.X)
    def ll(q):
        c, dd, b, e = q[0], q[1], np.exp(q[2]), np.exp(q[3])
        p = np.array([expit(c + (dd - c) / (1 + np.exp(np.clip(b * (x - np.log(e)), -700, 700)))).mean() for x in X])
        return binom.logpmf(K, N, p).sum()
    return ll
def fit(d):
    ll = make_ll(d); best = None
    for s in S:
        r = minimize(lambda q: -ll(q), s, method='L-BFGS-B', bounds=BND)
        if best is None or r.fun < best.fun: best = r
    return best, ll
VARIANTS = {
 'A_core_RCT_monotherapy': ['core'],
 'B_core_plus_new_trials': ['core', 'new'],
 'C_all_main': ['core', 'new', 'new_rw'],
 'D_all_Ricciuti_instead_of_Aguilar': ['core', 'new', 'new_rw_noAguilar', 'sens_ricciuti'],
 'E_all_plus_KN042_China': ['core', 'new', 'new_rw', 'sens_china'],
}
def subset(roles):
    m = D.role.isin(roles)
    if 'new_rw_noAguilar' in roles: m |= (D.role == 'new_rw') & (D.study != 'Aguilar 2019')
    return D[m].reset_index(drop=True)
if __name__ == '__main__':
    out = {}
    for name, roles in VARIANTS.items():
        d = subset(roles); r, ll = fit(d); q = r.x
        th = [q[0], q[1], np.exp(q[2]), np.exp(q[3])]
        orr = [round(float(expit(fpl(x, th))), 3) for x in [0.005, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0]]
        print(f'{name}: {d.study.nunique()} studies, {len(d)} intervals, ll {-r.fun:.2f}, slope {th[2]:.3g}, ED50 {100*th[3]:.1f}%, '
              f'low {expit(th[1]):.3f}, high {expit(th[0]):.3f} | ORR at 0.5/10/25/50/75/90/100%: {orr}', flush=True)
        out[name] = dict(q=q.tolist(), ll=-r.fun, studies=int(d.study.nunique()), intervals=len(d))
    json.dump(out, open(RES / 'res_lit.json', 'w'), indent=1)
