"""Independent exact checker (standard library only) for: largest copy of P inside Q, P and Q centrally
symmetric Platonic solids.  Uses its own Q(sqrt5) arithmetic, builds the solids from vertex lists, computes the
facets of Q and the rotation groups by exact enumeration, and re-checks every leaf of the branch and bound.

Claim checked: F(R) := max_{i,j} a_j . R v_i >= F* for every rotation R, with equality only at the listed optima
(up to symmetry).  Since P, Q are centrally symmetric, s(R) = 1/F(R) is the largest scale of R P inside Q.
Usage: python3 verify.py P Q leaves.npy local1.json[,local2.json...]
"""
import sys, json, itertools, math, time
from fractions import Fraction as Fr

# ---------- Q(sqrt5): numbers a + b sqrt5 stored as a pair of Fractions ----------
def K(a, b=0): return (Fr(a), Fr(b))
def kadd(x, y): return (x[0] + y[0], x[1] + y[1])
def ksub(x, y): return (x[0] - y[0], x[1] - y[1])
def kmul(x, y): return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def kneg(x): return (-x[0], -x[1])
def kinv(x):
    n = x[0] * x[0] - 5 * x[1] * x[1]; return (x[0] / n, -x[1] / n)
def ksign(x):
    a, b = x
    if b == 0: return (a > 0) - (a < 0)
    if a == 0: return (b > 0) - (b < 0)
    if (a > 0) == (b > 0): return 1 if a > 0 else -1
    d = a * a - 5 * b * b
    if d == 0: return 0
    return (1 if a > 0 else -1) if d > 0 else (1 if b > 0 else -1)
def kcmp(x, y): return ksign(ksub(x, y))
def kf(x): return float(x[0]) + float(x[1]) * math.sqrt(5)
def kabs(x): return x if ksign(x) >= 0 else kneg(x)
Z = K(0); ONE = K(1); PHI = K(Fr(1, 2), Fr(1, 2))

def vdot(u, v):
    s = Z
    for a, b in zip(u, v): s = kadd(s, kmul(a, b))
    return s
def vsub(u, v): return tuple(ksub(a, b) for a, b in zip(u, v))
def vcross(u, v):
    return (ksub(kmul(u[1], v[2]), kmul(u[2], v[1])), ksub(kmul(u[2], v[0]), kmul(u[0], v[2])),
            ksub(kmul(u[0], v[1]), kmul(u[1], v[0])))
def mvec(M, v): return tuple(vdot(r, v) for r in M)
def mmul(A, B): return tuple(tuple(vdot(A[r], tuple(B[k][c] for k in range(3))) for c in range(3)) for r in range(3))
def mT(A): return tuple(tuple(A[c][r] for c in range(3)) for r in range(3))
def det3(A):
    return kadd(ksub(kmul(A[0][0], ksub(kmul(A[1][1], A[2][2]), kmul(A[1][2], A[2][1]))),
                     kmul(A[0][1], ksub(kmul(A[1][0], A[2][2]), kmul(A[1][2], A[2][0])))),
                kmul(A[0][2], ksub(kmul(A[1][0], A[2][1]), kmul(A[1][1], A[2][0]))))

# ---------- solids from vertex lists ----------
# a + b sqrt5 pairs; phi = (1+sqrt5)/2.  Orientation: same rotation group as the icosahedron below (checked at run time).
ARCH_GEN = {
    'ID': [((0, 0), (Fr(1, 2), Fr(1, 2)), (0, 0)), ((Fr(1, 2), 0), (Fr(3, 4), Fr(1, 4)), (Fr(1, 4), Fr(1, 4)))],      # (0, phi, 0), (1/2, phi^2/2, phi/2)
    'tI': [((0, 0), (1, 0), (Fr(3, 2), Fr(3, 2))), ((1, 0), (Fr(5, 2), Fr(1, 2)), (1, 1)), ((Fr(1, 2), Fr(1, 2)), (2, 0), (2, 1))],
    'tD': [((0, 0), (Fr(5, 2), Fr(1, 2)), (Fr(-1, 2), Fr(1, 2))), ((Fr(-1, 2), Fr(1, 2)), (1, 1), (Fr(1, 2), Fr(1, 2))),
           ((Fr(1, 2), Fr(1, 2)), (Fr(3, 2), Fr(1, 2)), (2, 0))],
    'RID': [((1, 0), (2, 1), (1, 0)), ((Fr(3, 2), Fr(1, 2)), (1, 1), (Fr(1, 2), Fr(1, 2))), ((Fr(5, 2), Fr(1, 2)), (Fr(3, 2), Fr(1, 2)), (0, 0))],
}
def allsigns(p):
    out = []
    for s in itertools.product((1, -1), repeat=3):
        v = tuple(kmul(K(s[k]), p[k]) for k in range(3))
        if v not in out: out.append(v)
    return out
def cyc(p): return [p, (p[1], p[2], p[0]), (p[2], p[0], p[1])]
def vertices(name):
    if name == 'C': return allsigns((ONE, ONE, ONE))
    if name in ARCH_GEN:   # icosahedral Archimedean solids: all sign changes and cyclic permutations of generators
        V = []
        for g in ARCH_GEN[name]:
            p = tuple(K(Fr(a), Fr(b)) for a, b in g)
            for q in allsigns(p):
                for r in cyc(q):
                    if r not in V: V.append(r)
        return V
    if name == 'T': return [(ONE, ONE, ONE), (ONE, K(-1), K(-1)), (K(-1), ONE, K(-1)), (K(-1), K(-1), ONE)]
    if name == 'O':
        return [tuple(K(s) if i == k else Z for i in range(3)) for k in range(3) for s in (1, -1)]
    if name == 'I':
        V = []
        for p in allsigns((Z, ONE, PHI)):
            for q in cyc(p):
                if q not in V: V.append(q)
        return V
    if name == 'D':   # dodecahedron = convex hull of the face centres of the icosahedron (rescaled), built below
        V = []
        for (a, d) in facets_of(vertices('I')):
            V.append(tuple(kmul(c, kinv(d)) for c in a))  # a.x = d on facet; polar point a/d ... scaled later
        return V
    raise ValueError(name)

def facets_of(V):
    """Exact facet enumeration: returns list of (n, d) with n.x <= d for all vertices, n.x = d on >= 3
    vertices, n primitive up to positive scaling (normalised so that d = 1)."""
    F = []
    for p, q, r in itertools.combinations(range(len(V)), 3):
        n = vcross(vsub(V[q], V[p]), vsub(V[r], V[p]))
        if all(ksign(c) == 0 for c in n): continue
        d = vdot(n, V[p]); side = [ksign(ksub(vdot(n, x), d)) for x in V]
        if all(s <= 0 for s in side): pass
        elif all(s >= 0 for s in side): n = tuple(kneg(c) for c in n); d = kneg(d)
        else: continue
        assert ksign(d) > 0
        inv = kinv(d); a = tuple(kmul(c, inv) for c in n)
        if (a, ONE) not in F: F.append((a, ONE))
    return F

def rot_group(V):
    Vs = set(V); a = V[0]
    b = next(v for v in V if any(ksign(c) != 0 for c in vcross(a, v)))
    c = vcross(a, b)
    Am = ((a[0], b[0], c[0]), (a[1], b[1], c[1]), (a[2], b[2], c[2]))
    dA = det3(Am)
    # inverse via adjugate
    adj = [[None] * 3 for _ in range(3)]
    for r in range(3):
        for s in range(3):
            m = [[Am[i][j] for j in range(3) if j != s] for i in range(3) if i != r]
            cof = ksub(kmul(m[0][0], m[1][1]), kmul(m[0][1], m[1][0]))
            adj[s][r] = cof if (r + s) % 2 == 0 else kneg(cof)
    Ainv = tuple(tuple(kmul(adj[r][s], kinv(dA)) for s in range(3)) for r in range(3))
    G = []
    for a2 in V:
        if vdot(a2, a2) != vdot(a, a): continue
        for b2 in V:
            if vdot(b2, b2) != vdot(b, b) or vdot(a2, b2) != vdot(a, b): continue
            c2 = vcross(a2, b2)
            Bm = ((a2[0], b2[0], c2[0]), (a2[1], b2[1], c2[1]), (a2[2], b2[2], c2[2]))
            R = mmul(Bm, Ainv)
            if mmul(mT(R), R) != tuple(tuple(ONE if i == j else Z for j in range(3)) for i in range(3)): continue
            if det3(R) != ONE: continue
            if all(mvec(R, v) in Vs for v in V) and R not in G: G.append(R)
    return G

def ksqrt_exact(x):
    """sqrt of x in Q(sqrt5) if it lies in Q(sqrt5) (found by float search, verified exactly), else None."""
    f = math.sqrt(max(kf(x), 0.0))
    for den in (1, 2, 4, 8, 10, 11, 20, 22, 40, 44):
        for b in range(-80, 81):
            a = round((f - b / den * math.sqrt(5)) * den)
            y = K(Fr(a, den), Fr(b, den))
            if kmul(y, y) == x and ksign(y) >= 0: return y
    return None

def quat_of(R):
    """exact unit quaternion (w,x,y,z) with rotation matrix R, if its entries lie in Q(sqrt5)."""
    tr = kadd(kadd(R[0][0], R[1][1]), R[2][2])
    cands = []
    w = ksqrt_exact(kmul(kadd(ONE, tr), K(Fr(1, 4))))
    if w is not None and ksign(w) != 0:
        i4w = kinv(kmul(K(4), w))
        cands.append((w, kmul(ksub(R[2][1], R[1][2]), i4w), kmul(ksub(R[0][2], R[2][0]), i4w), kmul(ksub(R[1][0], R[0][1]), i4w)))
    else:  # w = 0: half turn, axis from R + I
        for k in range(3):
            xk = ksqrt_exact(kmul(kadd(ONE, kmul(K(2), R[k][k])) if False else kadd(kmul(K(Fr(1, 2)), kadd(R[k][k], ONE)), Z), ONE))
            if xk is not None and ksign(xk) != 0:
                v = [None] * 3; v[k] = xk
                for l in range(3):
                    if l != k: v[l] = kmul(kmul(K(Fr(1, 2)), R[k][l]), kinv(xk))
                cands.append((Z, v[0], v[1], v[2])); break
    for q in cands:
        if rot_of_quat(q) == R and vdot(q, q) == ONE: return q
    return None

def rot_of_quat(q):
    w, x, y, z = q
    m = lambda a, b: kmul(a, b)
    two = K(2)
    return ((ksub(ksub(kadd(m(w, w), m(x, x)), m(y, y)), m(z, z)), kmul(two, ksub(m(x, y), m(w, z))), kmul(two, kadd(m(x, z), m(w, y)))),
            (kmul(two, kadd(m(x, y), m(w, z))), ksub(ksub(kadd(m(w, w), m(y, y)), m(x, x)), m(z, z)), kmul(two, ksub(m(y, z), m(w, x)))),
            (kmul(two, ksub(m(x, z), m(w, y))), kmul(two, kadd(m(y, z), m(w, x))), ksub(ksub(kadd(m(w, w), m(z, z)), m(x, x)), m(y, y))))

def rat_rot(xc):
    """R(x) = M(x)/|x|^2 for rational x (exact rational entries, as Q(sqrt5) numbers)."""
    w, x, y, z = xc; n2 = w*w + x*x + y*y + z*z
    M = ((w*w+x*x-y*y-z*z, 2*(x*y-w*z), 2*(x*z+w*y)), (2*(x*y+w*z), w*w-x*x+y*y-z*z, 2*(y*z-w*x)),
         (2*(x*z-w*y), 2*(y*z+w*x), w*w-x*x-y*y+z*z))
    return tuple(tuple(K(c / n2) for c in r) for r in M), n2

def sqrt_up(q):   # rational upper bound of sqrt(q), q >= 0 rational
    r = Fr(math.isqrt(int(q * 10 ** 24)) + 1, 10 ** 12)
    assert r * r >= q; return r
def sqrt_lo(q):
    r = Fr(math.isqrt(int(q * 10 ** 24)), 10 ** 12)
    assert r * r <= q; return r

def main(P, Q, leaves_file, local_files):
    t0 = time.time()
    VP = vertices(P); VQ = vertices(Q)
    A = [a for a, _ in facets_of(VQ)]
    print(f'{P}: {len(VP)} vertices; {Q}: {len(VQ)} vertices, {len(A)} facets (exact enumeration)')
    # central symmetry (needed for t = 0)
    assert all(tuple(kneg(c) for c in v) in VP for v in VP) and all(tuple(kneg(c) for c in v) in VQ for v in VQ)
    GP = rot_group(VP); GQ = rot_group(VQ)
    print('rotation group orders', len(GP), len(GQ))
    pairs = [(j, i) for j in range(len(A)) for i in range(len(VP))]
    # ----- optima and local lemma -----
    Fstar = None; copies = []; rho_min = None
    for lf in local_files:
        L = json.load(open(lf))
        R = tuple(tuple(K(Fr(a), Fr(b)) for a, b in row) for row in L['R'])
        assert mmul(mT(R), R) == tuple(tuple(ONE if i == j else Z for j in range(3)) for i in range(3)) and det3(R) == ONE
        vals = {(j, i): vdot(A[j], mvec(R, VP[i])) for (j, i) in pairs}
        F0 = max(vals.values(), key=kf)
        assert all(kcmp(v, F0) <= 0 for v in vals.values())
        if Fstar is None: Fstar = F0
        assert F0 == Fstar, 'optima with different values'
        act = [p for p in pairs if vals[p] == F0]
        RT = mT(R)
        g = [vcross(VP[i], mvec(RT, A[j])) for (j, i) in act]
        gam2 = None
        for p, q, r in itertools.combinations(range(len(g)), 3):
            n = vcross(vsub(g[q], g[p]), vsub(g[r], g[p]))
            if all(ksign(c) == 0 for c in n): continue
            d = vdot(n, g[p]); side = [ksign(ksub(vdot(n, x), d)) for x in g]
            if all(s <= 0 for s in side): pass
            elif all(s >= 0 for s in side): d = kneg(d)
            else: continue
            assert ksign(d) > 0, 'first-order sharpness fails'
            v = kmul(kmul(d, d), kinv(vdot(n, n)))
            if gam2 is None or kcmp(v, gam2) < 0: gam2 = v
        assert gam2 is not None, 'active gradients do not surround the origin (no local lemma)'
        L2 = max((kmul(vdot(A[j], A[j]), vdot(VP[i], VP[i])) for (j, i) in act), key=kf)
        rho = Fr(L['rho'])
        # need rho <= 1 and 0.53 rho L < gamma, i.e. (0.53 rho)^2 L^2 < gamma^2
        assert rho <= 1 and kcmp(kmul(K((Fr(53, 100) * rho) ** 2), L2), gam2) < 0
        rho_min = rho if rho_min is None else min(rho_min, rho)
        n0 = len(copies)
        for gq in GQ:
            for gp in GP:
                C = mmul(mmul(gq, R), gp)
                copies.append(C)
        copies = list(dict.fromkeys(copies))
        print(f'optimum from {lf}: F*={kf(F0):.15f}, active pairs {len(act)}, gamma^2={kf(gam2):.6f}, rho={float(rho)} '
              f'(local lemma OK), orbit adds {len(copies)-n0} rotations')
    rho = rho_min
    # symmetry quaternions: icosahedral side only (exact quaternions exist in Q(sqrt5))
    W = []
    for G, nm in ((GQ, Q), (GP, P)):
        if nm in ('I', 'D', 'ID', 'tI', 'tD', 'RID'):
            for R in G:
                q = quat_of(R); assert q is not None
                if q not in W and tuple(kneg(c) for c in q) not in W: W.append(q)
    W = [q for q in W if not (q[1] == Z and q[2] == Z and q[3] == Z)]
    print('symmetry quaternions used:', len(W))
    Wf = [[kf(c) for c in q] for q in W]
    Af = [[kf(c) for c in a] for a in A]; Vf = [[kf(c) for c in v] for v in VP]
    copf = [[[kf(c) for c in r] for r in C] for C in copies]
    # ----- leaves -----
    import numpy as np  # only used to read the leaf file
    leaves = np.load(leaves_file).tolist()
    # tiling: per chart, dyadic boxes, no duplicates/nesting, volume sum 1
    for chart in range(4):
        Ls = [(l[1], l[2], l[3], l[4]) for l in leaves if l[0] == chart]
        S = set(Ls); assert len(S) == len(Ls)
        vol = sum(Fr(1, 8 ** m) for (m, _, _, _) in Ls); assert vol == 1, (chart, vol)
        for (m, a, b, c) in Ls:
            mm, aa, bb, cc = m, a, b, c
            while mm > 0:
                mm -= 1; aa //= 2; bb //= 2; cc //= 2
                assert (mm, aa, bb, cc) not in S, 'nested leaves'
    print(f'tiling OK: {len(leaves)} leaves cover the 4 charts exactly')
    SQ3 = math.sqrt(3)
    cnt = {1: 0, 2: 0, 3: 0}
    for (chart, m, c0, c1, c2, typ, info) in leaves:
        h = Fr(1, 2 ** m)
        free = [Fr(-1) + (2 * c + 1) * h for c in (c0, c1, c2)]
        xc = free[:chart] + [Fr(1)] + free[chart:]
        Rc, n2 = rat_rot(xc)
        Rcf = [[kf(c) for c in r] for r in Rc]
        done = False
        # (1) prune: some pair with  a.Rc v - F* > 2 sqrt3 h |a||v| / |xc|   <=>  X > 0 and X^2 > 12 h^2 |a|^2|v|^2 / n2
        vals = []
        for (j, i) in pairs:
            Rv = [sum(Rcf[r][k] * Vf[i][k] for k in range(3)) for r in range(3)]
            vals.append((sum(Af[j][r] * Rv[r] for r in range(3)), j, i))
        vals.sort(reverse=True)
        for (fv, j, i) in vals[:4]:
            X = ksub(vdot(A[j], mvec(Rc, VP[i])), Fstar)
            if ksign(X) > 0:
                rhs = kmul(K(12 * h * h / n2), kmul(vdot(A[j], A[j]), vdot(VP[i], VP[i])))
                if kcmp(kmul(X, X), rhs) > 0:
                    done = True; cnt[1] += 1; break
        if done: continue
        # (2) symmetry: some w with |<x,w>| > |x_0| on the whole box
        x0max = K(1) if chart == 0 else K(abs(xc[0]) + h)
        order = sorted(range(len(W)), key=lambda k: -abs(sum(xc[t] * Wf[k][t] for t in range(4))))
        for k in order[:6]:
            w = W[k]
            ctr = Z
            for t in range(4): ctr = kadd(ctr, kmul(K(xc[t]), w[t]))
            rad = Z
            for t in range(4):
                if t != chart: rad = kadd(rad, kmul(K(h), kabs(w[t])))
            if kcmp(ksub(ctr, rad), x0max) > 0 or kcmp(kadd(ctr, rad), kneg(x0max)) < 0:
                done = True; cnt[2] += 1; break
        if done: continue
        # (3) local: angle(Rc, copy) + 2 asin(y) <= rho, y = sqrt3 h/|xc|
        y2 = 3 * h * h / n2
        yu = sqrt_up(y2)
        if yu < Fr(1, 2):
            du = 2 * yu / sqrt_lo(1 - yu * yu)          # asin(y) <= y / sqrt(1-y^2)
            zz = rho - du
            if zz > 0:
                U = 1 - zz * zz / 2 + zz ** 4 / 24      # cos(zz) <= U ; need cos(theta_c) >= U
                best = sorted(range(len(copies)), key=lambda k: -sum(Rcf[r][c] * copf[k][r][c] for r in range(3) for c in range(3)))
                for k in best[:3]:
                    C = copies[k]
                    tr = Z
                    for r in range(3):
                        for c in range(3): tr = kadd(tr, kmul(Rc[r][c], C[r][c]))
                    cos_c = kmul(ksub(tr, ONE), K(Fr(1, 2)))
                    if kcmp(cos_c, K(U)) >= 0:
                        done = True; cnt[3] += 1; break
        if not done:
            print('FAIL leaf', (chart, m, c0, c1, c2, typ)); return False
    print(f'all leaves verified: pruned {cnt[1]}, symmetry {cnt[2]}, local {cnt[3]}  ({time.time()-t0:.1f}s)')
    s = kinv(Fstar)
    print(f'THEOREM: max scale s* = 1/F* = {s[0]} + {s[1]} sqrt5 = {kf(s):.15f}  (in this checker\'s coordinates)')
    e2 = lambda V: min((vdot(vsub(u, v), vsub(u, v)) for u, v in itertools.combinations(V, 2)), key=kf)
    r2 = kmul(kmul(s, s), kmul(e2(VP), kinv(e2(VQ))))
    print(f'edge ratio^2 (edge of largest P / edge of Q) = {r2[0]} + {r2[1]} sqrt5 ; edge ratio = {math.sqrt(kf(r2)):.15f}')
    rr = ksqrt_exact(r2)
    if rr is not None: print(f'edge ratio = {rr[0]} + {rr[1]} sqrt5 (exact, verified by squaring)')
    return True

if __name__ == '__main__':
    ok = main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(','))
    print('PASS' if ok else 'FAIL')
