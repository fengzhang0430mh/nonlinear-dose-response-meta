"""Fit RDSO Step 1 for the NSCLC case study; saves parameters and Hessian to case_studies/results."""
import numpy as np
from common import r_optim_lbfgsb, fpl, RES
from nsclc_lik import loglik
para_ini = [1.0, 4.5, -1.5, np.log(10), np.log(1.5)]
p, ll, H, res = r_optim_lbfgsb(loglik, para_ini)
print('converged', res.success, res.message, 'nit', res.nit)
print('par', p, 'loglik', ll)
th = p[:4].copy(); th[3] = np.exp(th[3])
print('min,max,slope,ED50,sigma(step1)', th, np.exp(p[4]))
for x in [0.1, 1, 5, 10, 50, 100]: print(x, fpl(x, th))
np.save(RES / 'nsclc_par.npy', p); np.save(RES / 'nsclc_H.npy', H)
print('H', H)
