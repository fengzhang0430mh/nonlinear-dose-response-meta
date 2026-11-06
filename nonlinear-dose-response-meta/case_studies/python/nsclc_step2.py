"""RDSO Step 2 (residual SD) for the NSCLC case study and simulated gray points for Figure 4."""
import numpy as np
from common import r_optim_lbfgsb, fpl, RES
import nsclc_lik as L
from rrng import RRNG, RBeta
p = np.load(RES / 'nsclc_par.npy'); th = p[:4].copy(); th[3] = np.exp(th[3])
def sdobj(par):
    sig = np.exp(par[0]); tot = 0.0
    for lx, ysd in zip(L.logX, L.d['sd']):
        y = th[0] + (th[1] - th[0]) / (1 + np.exp(th[2] * (lx - np.log(th[3]))))
        v = y.var(1, ddof=1)
        tot += (ysd - np.sqrt(np.mean(v + sig**2)))**2
    return -tot
ps, val, H2, res = r_optim_lbfgsb(sdobj, [np.exp(p[4])])
sigma = float(np.exp(ps[0])); print('sigma step2', sigma, res.message)
np.save(RES / 'nsclc_sigma.npy', sigma)
r = RRNG(2025); B = RBeta(r)
x = np.array([B.draw(0.258, 0.731) for _ in range(300)]) * 100
x = np.maximum(x, 0.1)
y = fpl(x, th) + r.rnorm(300, 0, sigma)
np.save(RES / 'nsclc_sim.npy', np.c_[x, y])
inr = (y >= 0) & (y <= 5)
print('n in range', inr.sum()); print(np.round(np.c_[x, y][inr][:25], 2))
