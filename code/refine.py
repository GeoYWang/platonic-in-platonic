"""Refine a numerical optimum: identify active constraints and solve them to high precision (mpmath)."""
import numpy as np, sys, mpmath as mp
from numeric import Prob, qrot
from scipy.optimize import minimize
mp.mp.dps = 60

def polish(pr, q, iters=3):
    # alternate: LP at q, then minimize -s with Powell from there
    f = lambda x: -pr.s(qrot(x))
    for _ in range(iters):
        r = minimize(f, q, method='Nelder-Mead', options={'xatol': 1e-14, 'fatol': 1e-16, 'maxiter': 20000})
        q = r.x / np.linalg.norm(r.x)
    return q

def active(pr, q, tol=1e-7):
    R = qrot(q)
    s, res = pr.s(R, full=True)
    x = res.x
    C = (pr.V @ R.T) @ pr.N.T
    nv, nf = C.shape
    slack = 1 - (s * C + (pr.N @ x[1:])[None, :])
    act = [(i, j) for i in range(nv) for j in range(nf) if slack[i, j] < tol]
    return s, x[1:], act, slack

def mp_solve(pr, q, t, s, act, phi_exact=True):
    sq5 = mp.sqrt(5); ph = (1 + sq5) / 2
    # rebuild data in mp from float data by recognizing entries in Q(sqrt5)
    def rec(v):
        # v = a + b*phi with a,b small rationals
        for den in (1, 2, 3, 4, 6, 8, 12, 24):
            for b in range(-60, 61):
                a = round((v - b / den * float(ph)) * den)
                if abs(a / den + b / den * float(ph) - v) < 1e-11:
                    return mp.mpf(a) / den + mp.mpf(b) / den * ph
        raise ValueError(v)
    V = [[rec(c) for c in row] for row in pr.V]
    N = [[rec(c) for c in row] for row in pr.N]
    def Rq(w, x, y, z):
        n2 = w*w + x*x + y*y + z*z
        return [[(w*w+x*x-y*y-z*z)/n2, 2*(x*y-w*z)/n2, 2*(x*z+w*y)/n2],
                [2*(x*y+w*z)/n2, (w*w-x*x+y*y-z*z)/n2, 2*(y*z-w*x)/n2],
                [2*(x*z-w*y)/n2, 2*(y*z+w*x)/n2, (w*w-x*x-y*y+z*z)/n2]]
    def F(u):
        w, x, y, z, t0, t1, t2, ss = u
        R = Rq(w, x, y, z)
        out = []
        for (i, j) in act:
            Rv = [sum(R[a][b] * V[i][b] for b in range(3)) for a in range(3)]
            out.append(ss * sum(N[j][a] * Rv[a] for a in range(3)) + N[j][0]*t0 + N[j][1]*t1 + N[j][2]*t2 - 1)
        out.append(w*w + x*x + y*y + z*z - 1)
        return out
    u = [mp.mpf(c) for c in list(q) + list(t) + [s]]
    for it in range(60):
        Fv = mp.matrix(F(u))
        J = mp.matrix(len(Fv), 8)
        h = mp.mpf(10) ** (-30)
        for k in range(8):
            u2 = list(u); u2[k] += h
            F2 = F(u2)
            for r in range(len(Fv)):
                J[r, k] = (F2[r] - Fv[r]) / h
        # least squares step
        JT = J.T
        du = mp.lu_solve(JT * J, -(JT * Fv))
        u = [u[k] + du[k] for k in range(8)]
        if mp.norm(du) < mp.mpf(10) ** (-45):
            break
    return u, mp.norm(mp.matrix(F(u)))

if __name__ == '__main__':
    P, Q = sys.argv[1], sys.argv[2]
    q0 = np.array([float(c) for c in sys.argv[3].split(',')])
    pr = Prob(P, Q)
    q = polish(pr, q0)
    s, t, act, slack = active(pr, q, 1e-6)
    print('s(float) =', s, 'ratio', s * pr.ratio, 'active', len(act), act)
    u, res = mp_solve(pr, q, t, s, act)
    print('residual', mp.nstr(res, 5))
    print('q* =', [mp.nstr(c, 40) for c in u[:4]])
    print('t* =', [mp.nstr(c, 40) for c in u[4:7]])
    print('s* =', mp.nstr(u[7], 50), ' ratio', mp.nstr(u[7] * mp.mpf(pr.ratio), 30))
    print('identify s*:', mp.identify(u[7], ['sqrt(5)']))
