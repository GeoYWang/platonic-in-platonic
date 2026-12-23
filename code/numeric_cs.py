"""Centrally symmetric P, Q: t = 0 is optimal, so s(R) = 1 / F(R), F(R) = max_{i,j} a_j . R v_i.
Multistart minimisation of F over rotations, then high-precision refinement of the active system."""
import numpy as np, sys, mpmath as mp
from scipy.optimize import minimize
from solids import verts, facets, edge
from numeric import qrot

def setup(P, Q):
    V = verts(P); N, H = facets(Q); A = N / H[:, None]
    return V, A, edge(P) / edge(Q)

def F(V, A, R):
    return np.max(A @ R @ V.T)

def search(P, Q, starts=300, seed=1):
    V, A, ratio = setup(P, Q)
    rng = np.random.default_rng(seed)
    res = []
    for k in range(starts):
        q0 = rng.normal(size=4)
        r = minimize(lambda q: F(V, A, qrot(q)), q0, method='Nelder-Mead',
                     options={'xatol': 1e-13, 'fatol': 1e-15, 'maxiter': 6000})
        q = r.x / np.linalg.norm(r.x)
        res.append((r.fun, q))
    res.sort(key=lambda t: t[0])
    return V, A, ratio, res

def refine(V, A, q, tol=1e-6, dps=60):
    mp.mp.dps = dps
    R = qrot(q); C = A @ R @ V.T; Fv = C.max()
    act = [(j, i) for j in range(C.shape[0]) for i in range(C.shape[1]) if C[j, i] > Fv - tol]
    Vm = [[mp.mpf(c) for c in r] for r in V]
    # data are floats of Q(sqrt5) numbers; rebuild exactly
    from exact import recognize_q5
    s5 = mp.sqrt(5)
    conv = lambda x: (lambda z: mp.mpf(z.a.numerator) / z.a.denominator + mp.mpf(z.b.numerator) / z.b.denominator * s5)(recognize_q5(x))
    Vm = [[conv(c) for c in r] for r in V]; Am = [[conv(c) for c in r] for r in A]
    def Rq(w, x, y, z):
        n2 = w*w + x*x + y*y + z*z
        return [[(w*w+x*x-y*y-z*z)/n2, 2*(x*y-w*z)/n2, 2*(x*z+w*y)/n2],
                [2*(x*y+w*z)/n2, (w*w-x*x+y*y-z*z)/n2, 2*(y*z-w*x)/n2],
                [2*(x*z-w*y)/n2, 2*(y*z+w*x)/n2, (w*w-x*x-y*y+z*z)/n2]]
    def G(u):
        w, x, y, z, f = u; R = Rq(w, x, y, z)
        out = [sum(Am[j][a] * sum(R[a][b] * Vm[i][b] for b in range(3)) for a in range(3)) - f for (j, i) in act]
        out.append(w*w + x*x + y*y + z*z - 1)
        return out
    u = [mp.mpf(c) for c in q] + [mp.mpf(Fv)]
    for it in range(80):
        g = mp.matrix(G(u)); J = mp.matrix(len(g), 5); h = mp.mpf(10) ** (-(dps // 2))
        for k in range(5):
            u2 = list(u); u2[k] += h; g2 = G(u2)
            for r in range(len(g)): J[r, k] = (g2[r] - g[r]) / h
        du = mp.lu_solve(J.T * J, -(J.T * g)); u = [u[k] + du[k] for k in range(5)]
        if mp.norm(du) < mp.mpf(10) ** (-(dps - 15)): break
    return u, act, mp.norm(mp.matrix(G(u)))

if __name__ == '__main__':
    P, Q = sys.argv[1], sys.argv[2]; n = int(sys.argv[3])
    V, A, ratio, res = search(P, Q, n)
    vals = [r[0] for r in res]
    print(P, 'in', Q, ': best F =', vals[0], 's =', 1 / vals[0], 'edge ratio =', ratio / vals[0])
    print('distinct local minima of F (rounded 1e-7):', sorted(set(round(v, 7) for v in vals))[:12])
    u, act, resid = refine(V, A, res[0][1])
    w, x, y, z, f = u
    R = [[1-2*(y*y+z*z), 2*(x*y-w*z), 2*(x*z+w*y)], [2*(x*y+w*z), 1-2*(x*x+z*z), 2*(y*z-w*x)], [2*(x*z-w*y), 2*(y*z+w*x), 1-2*(x*x+y*y)]]
    print('active pairs', len(act), 'residual', mp.nstr(resid, 3))
    print('F* =', mp.nstr(f, 40), mp.identify(f, ['sqrt(5)']), ' ratio =', mp.nstr(mp.mpf(ratio) / f, 30))
    print('R* =')
    for r in R: print('  ', [mp.nstr(c, 30) for c in r], [mp.identify(c, ['sqrt(5)']) for c in r])
    print('Rstar_float=' + repr([[float(c) for c in r] for r in R]))
