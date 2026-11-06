import numpy as np, json, warnings, sys
warnings.filterwarnings('ignore')
from multiprocessing import Pool
from scipy.optimize import minimize
import fit_lit as F
from common import fpl, RES
name = sys.argv[1]
d = F.subset(F.VARIANTS[name]); ll = F.make_ll(d)
res = json.load(open(RES / 'res_lit.json'))[name]; q0 = np.array(res['q']); LM = res['ll']; CUT = LM - 1.92073
def prof(k, v):
    best = None
    for s in F.S + [list(q0)]:
        s = np.array(s, float); s[k] = v
        r = minimize(lambda z: -ll(np.insert(z, k, v)), np.delete(s, k), method='L-BFGS-B', bounds=[b for i, b in enumerate(F.BND) if i != k])
        if best is None or r.fun < best.fun: best = r
    return -best.fun, np.insert(best.x, k, v)
starts = [q0]; prof_out = {}
for k, lab, vals in [(2, 'slope', [0.5, 1, 1.5, 2, 3, 5, 8, 12, 20, 50]), (3, 'ED50', [0.4, 0.5, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0])]:
    for v in vals:
        l, x = prof(k, np.log(v)); prof_out[f'{lab}={v}'] = round(l - LM, 3)
        if l >= CUT: starts.append(x)
print(name, 'profile (loglik - max; inside 95% CI if > -1.92):', prof_out, flush=True)
cons = [{'type': 'ineq', 'fun': lambda z: ll(z) - CUT}]
def fx(z, x): return fpl(x, [z[0], z[1], np.exp(z[2]), np.exp(z[3])])
def band_at(x):
    vals = [fx(s, x) for s in starts]
    for s in starts[:8]:
        for sg in (1, -1):
            r = minimize(lambda z: sg * fx(z, x), s, method='SLSQP', bounds=F.BND, constraints=cons, options=dict(maxiter=100, ftol=1e-7))
            if ll(r.x) >= CUT - 1e-6: vals.append(fx(r.x, x))
    return x, fx(q0, x), min(vals), max(vals)
if __name__ == '__main__':
    xs = [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0]
    with Pool(4) as p: out = p.map(band_at, xs)
    np.save(RES / f'band_lit_{name}.npy', np.array(out))
    for o in out: print(np.round(o, 3))
    json.dump(prof_out, open(RES / f'prof_lit_{name}.json', 'w'))
