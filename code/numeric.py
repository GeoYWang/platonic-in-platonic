"""Numerical search for the largest copy of P inside Q (s(R) by LP, multistart over rotations)."""
import numpy as np, sys
from scipy.optimize import linprog, minimize
from solids import verts, facets, edge

def qrot(q):
    q = np.asarray(q, float); w, x, y, z = q / np.linalg.norm(q)
    return np.array([[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)],
                     [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)],
                     [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]])

class Prob:
    def __init__(self, P, Q):
        self.P, self.Q = P, Q
        self.V = verts(P); self.V -= self.V.mean(0)
        self.N, self.H = facets(Q)
        self.N = self.N / self.H[:, None]  # n.x <= 1
        self.ratio = edge(P) / edge(Q)
    def s(self, R, full=False):
        C = (self.V @ R.T) @ self.N.T  # C[i,j] = a_j . R v_i
        nv, nf = C.shape
        A = np.zeros((nv * nf, 4))
        A[:, 0] = C.reshape(-1)
        A[:, 1:] = np.repeat(self.N[None], nv, 0).reshape(-1, 3)
        res = linprog([-1, 0, 0, 0], A_ub=A, b_ub=np.ones(nv * nf),
                      bounds=[(0, None)] + [(None, None)] * 3, method='highs')
        if full:
            return -res.fun, res
        return -res.fun

def search(P, Q, starts=200, seed=0):
    pr = Prob(P, Q)
    rng = np.random.default_rng(seed)
    best = (0, None)
    vals = []
    for k in range(starts):
        q0 = rng.normal(size=4)
        f = lambda q: -pr.s(qrot(q))
        r = minimize(f, q0, method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-14, 'maxiter': 2500})
        vals.append(-r.fun)
        if -r.fun > best[0]:
            best = (-r.fun, r.x / np.linalg.norm(r.x))
    return pr, best, sorted(vals)[::-1]

if __name__ == '__main__':
    P, Q = sys.argv[1], sys.argv[2]
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    pr, best, vals = search(P, Q, n)
    print(P, 'in', Q, 'best s =', best[0], 'edge ratio =', best[0] * pr.ratio, 'q =', list(best[1]))
    print('top values (edge ratio):', [round(v * pr.ratio, 9) for v in vals[:15]])
    print('distinct local maxima (edge ratio):', sorted(set(round(v * pr.ratio, 6) for v in vals))[::-1][:10])
