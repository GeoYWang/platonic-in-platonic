import numpy as np, sys, mpmath as mp
from numeric import Prob, qrot
from refine import active, mp_solve
P, Q = sys.argv[1], sys.argv[2]
q = np.array([float(c) for c in sys.argv[3].split(',')]); q /= np.linalg.norm(q)
tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-5
pr = Prob(P, Q)
s, t, act, slack = active(pr, q, tol)
print('sorted slacks:', np.sort(slack.reshape(-1))[:30])
print('s(float) =', s, 'ratio', s * pr.ratio, 'active', len(act), act)
u, res = mp_solve(pr, q, t, s, act)
print('residual', mp.nstr(res, 5))
print('q* =', [mp.nstr(c, 40) for c in u[:4]])
print('t* =', [mp.nstr(c, 40) for c in u[4:7]])
print('s* =', mp.nstr(u[7], 50), ' ratio', mp.nstr(u[7] * mp.mpf(pr.ratio), 30))
print('identify s*:', mp.identify(u[7], ['sqrt(5)']))
