"""NSCLC RMST case study (Section 5.1): data preparation and RDSO Step 1 log-likelihood (Python re-implementation of
case_studies/R/nsclc_tsia_band.R / Functions_TSIA_2.R with identical random numbers)."""
import numpy as np, pandas as pd, json
from scipy.special import logsumexp
from scipy.stats import norm
from common import *
from pathlib import Path
raw = pd.read_csv(Path(__file__).resolve().parent.parent / 'data' / 'NSCLC_feed.csv')
imap = pd.DataFrame({'PDL1': ["0%-1%", "1%-5%", "5%-10%", "10%-50%", "50%-80%", "80%-100%"],
                     'start': [0.01, 1, 5, 10, 50, 80], 'end': [1, 5, 10, 50, 80, 100]})
N_EFF = 50
d = raw[raw.se > 0].merge(imap, on='PDL1', how='left').sort_values('start', kind='stable').reset_index(drop=True)
d['mean'] = d.est; d['sd'] = d.se * np.sqrt(N_EFF); d['n'] = N_EFF
M = 500
X = [sample_beta_trunc(N_EFF, M, s, e, 100.0) for s, e in zip(d.start, d.end)]   # draws fixed (seed reset each call)
logX = [np.log(x) for x in X]
def loglik(para):
    th = np.array(para[:4], float); th[3] = np.exp(th[3]); sig = np.exp(para[4])
    tot = 0.0
    for lx, ym in zip(logX, d['mean']):
        y = th[0] + (th[1] - th[0]) / (1 + np.exp(th[2] * (lx - np.log(th[3]))))
        mu = y.mean(1); vf = y.var(1, ddof=1)
        sdm = np.sqrt((vf + sig**2) / N_EFF)
        tot += logsumexp(norm.logpdf(ym, mu, sdm)) - np.log(M)
    return tot
