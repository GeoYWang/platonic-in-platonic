"""High-precision refinement of an optimum of s(R) (with translations), and an exactly checked rational
lower-bound placement.  Usage: refine_lp.py P Q q0(comma) tol out.json"""
import numpy as np, sys, json, mpmath as mp
from fractions import Fraction as Fr
from numeric import Prob, qrot
from refine import active, mp_solve
import verify as X
mp.mp.dps = 60
P, Q = sys.argv[1], sys.argv[2]
q = np.array([float(c) for c in sys.argv[3].split(',')]); q /= np.linalg.norm(q)
tol = float(sys.argv[4]); out = sys.argv[5]
pr = Prob(P, Q)
s, t, act, slack = active(pr, q, tol)
print('slacks sorted:', np.sort(slack.reshape(-1))[:20])
print('active', len(act))
u, res = mp_solve(pr, q, t, s, act)
print('residual', mp.nstr(res, 3), 's* =', mp.nstr(u[7], 40), 'edge ratio', mp.nstr(u[7] * mp.mpf(pr.ratio), 30))
# check all constraints at the refined point (float mp)
w, x, y, z = u[:4]
def Rq(w, x, y, z):
    n2 = w*w + x*x + y*y + z*z
    return [[(w*w+x*x-y*y-z*z)/n2, 2*(x*y-w*z)/n2, 2*(x*z+w*y)/n2],[2*(x*y+w*z)/n2, (w*w-x*x+y*y-z*z)/n2, 2*(y*z-w*x)/n2],[2*(x*z-w*y)/n2, 2*(y*z+w*x)/n2, (w*w-x*x-y*y+z*z)/n2]]
# exact lower bound in verify.py coordinates (same as solids for T, I; for D: check scale)
VP = X.vertices(P); VQ = X.vertices(Q); A = [a for a, _ in X.facets_of(VQ)]
# scale between solids.py P and verify P (D differs)
import solids
sc = np.linalg.norm(solids.verts(P)[0]) / np.sqrt(X.kf(X.vdot(VP[0], VP[0])))
sQ = np.linalg.norm(solids.verts(Q)[0]) / np.sqrt(X.kf(X.vdot(VQ[0], VQ[0])))   # circumradius ratio (vertex-transitive solids)
print('scale P (solids/verify)', sc, ' inradius ratio Q (solids/verify)', sQ)
D = 10 ** 18
qr = [Fr(int(mp.nint(c * D)), D) for c in u[:4]]
Rr, n2 = X.rat_rot(qr)
s_v = u[7] * sc / sQ                    # s in verify coordinates
tv = [c / sQ for c in u[4:7]]
best = None
for shrink in (Fr(1, 10 ** 15), Fr(1, 10 ** 13), Fr(1, 10 ** 11), Fr(1, 10 ** 9)):
    sr = Fr(int(mp.floor(s_v * D)), D) * (1 - shrink)
    tr = [Fr(int(mp.nint(c * D)), D) for c in tv]
    ok = True
    for a in A:
        at = X.K(sum(X.kmul(a[k], X.K(tr[k]))[0] * 0 for k in range(3)))
        at = X.Z
        for k in range(3): at = X.kadd(at, X.kmul(a[k], X.K(tr[k])))
        for v in VP:
            val = X.kadd(X.kmul(X.K(sr), X.vdot(a, X.mvec(Rr, v))), at)
            if X.kcmp(val, X.ONE) > 0: ok = False; break
        if not ok: break
    print('shrink', shrink, 'feasible', ok)
    if ok: best = (sr, tr); break
sr, tr = best
e2 = lambda V: min((X.vdot(X.vsub(a, b), X.vsub(a, b)) for i, a in enumerate(V) for b in V[i+1:]), key=X.kf)
r2 = X.kmul(X.K(sr * sr), X.kmul(e2(VP), X.kinv(e2(VQ))))
print('rigorous lower bound: s >=', float(sr), ' edge ratio^2 >=', X.kf(r2), ' edge ratio >=', mp.nstr(mp.sqrt(X.kf(r2)), 20))
json.dump(dict(P=P, Q=Q, quat=[str(c) for c in qr], t=[str(c) for c in tr], s=str(sr),
               s_star_numeric=mp.nstr(s_v, 40), edge_ratio_numeric=mp.nstr(u[7] * mp.mpf(pr.ratio), 40),
               active=[list(map(int, a)) for a in act]), open(out, 'w'), indent=1)
