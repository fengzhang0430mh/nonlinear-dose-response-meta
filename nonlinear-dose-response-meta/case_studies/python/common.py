import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import beta as betad
from rrng import RRNG
from pathlib import Path
RES = Path(__file__).resolve().parent.parent / "results"   # case_studies/results
BETA_A, BETA_B = 0.258, 0.731

def fpl(x, th):
    return th[0] + (th[1] - th[0]) / (1 + np.exp(th[2] * (np.log(x) - np.log(th[3]))))

def sample_beta_trunc(n, m, start, end, scale):
    lo = betad.cdf(start / scale, BETA_A, BETA_B); hi = betad.cdf(end / scale, BETA_A, BETA_B)
    r = RRNG(12345)
    if lo >= hi:
        return np.full((m, n), (start + end) / 2)
    u = r.runif(n * m, lo, hi)
    x = betad.ppf(u, BETA_A, BETA_B) * scale
    return x.reshape((n, m)).T          # R matrix(x, nrow=m): column-major

def r_grad(f, x, eps=1e-3, lower=None, upper=None):
    g = np.zeros_like(x)
    for i in range(len(x)):
        xp = x.copy(); xm = x.copy()
        e1 = e2 = eps
        if upper is not None and x[i] + eps > upper[i]:
            xp[i] = upper[i]; e1 = upper[i] - x[i]
        else: xp[i] = x[i] + eps
        if lower is not None and x[i] - eps < lower[i]:
            xm[i] = lower[i]; e2 = x[i] - lower[i]
        else: xm[i] = x[i] - eps
        g[i] = (f(xp) - f(xm)) / (e1 + e2)
    return g

def r_optim_lbfgsb(fn, par, lower=None, upper=None, maxit=100):
    """Mimic optim(par, fn, method='L-BFGS-B', control=list(factr=1e7, fnscale=-1), hessian=TRUE)."""
    neg = lambda p: -fn(p)
    bounds = None if lower is None else list(zip(lower, upper))
    res = minimize(neg, np.array(par, float), method='L-BFGS-B',
                   jac=lambda p: r_grad(neg, p, 1e-3, lower, upper), bounds=bounds,
                   options=dict(ftol=1e7 * np.finfo(float).eps, gtol=0.0, maxcor=5, maxiter=maxit))
    p = res.x
    # optimhess: Hessian of fn (unscaled), central differences of numerical gradient
    k = len(p); H = np.zeros((k, k)); eps = 1e-3
    g = lambda q: r_grad(fn, q, 1e-3, lower, upper)
    for i in range(k):
        a = p.copy(); b = p.copy(); a[i] += eps; b[i] -= eps
        H[i] = (g(a) - g(b)) / (2 * eps)
    H = 0.5 * (H + H.T)
    return p, fn(p), H, res
