"""Floating-point branch and bound over SO(3) (quaternion cube charts) for centrally symmetric P in Q.
Produces leaves with certificates, to be re-checked exactly by verify.py.

Chart k (k=0..3): x in R^4 with x_k = 1, other coordinates in [-1,1]^3; rotation R(x) = M(x)/|x|^2.
Box = (chart, level m, integer vector c in {0..2^m-1}^3): free coords in [-1 + 2c/2^m, -1 + 2(c+1)/2^m],
half width h = 2^-m, centre x_c.
For x in box: |R(x)v - R(x_c)v| <= 2 sqrt3 h |v| / |x_c|.
Leaf types: 'P' pruned: some pair (j,i) has a_j.R_c v_i - 2 sqrt3 h L/|x_c| > F*  (so s < s* on the box)
            'S' symmetric discard: some w (quaternion of a symmetry) has |<x,w>| > |x_0| on the box
            'L' local: box inside the rotation ball of radius rho around a copy g R* h (local lemma)
"""
import numpy as np, sys, json, time
from fractions import Fraction as Fr
from solids import verts, facets
import exact

SQ3 = 3 ** 0.5

def quat_to_R(X):
    w, x, y, z = X[:, 0], X[:, 1], X[:, 2], X[:, 3]
    n2 = w*w + x*x + y*y + z*z
    M = np.empty((len(X), 3, 3))
    M[:, 0, 0] = w*w+x*x-y*y-z*z; M[:, 0, 1] = 2*(x*y-w*z); M[:, 0, 2] = 2*(x*z+w*y)
    M[:, 1, 0] = 2*(x*y+w*z); M[:, 1, 1] = w*w-x*x+y*y-z*z; M[:, 1, 2] = 2*(y*z-w*x)
    M[:, 2, 0] = 2*(x*z-w*y); M[:, 2, 1] = 2*(y*z+w*x); M[:, 2, 2] = w*w-x*x-y*y+z*z
    return M / n2[:, None, None], np.sqrt(n2)

def centres(chart, m, C):
    h = 2.0 ** -m
    free = -1 + (2 * C + 1) * h
    X = np.insert(free, chart, 1.0, axis=1)
    return X, h

def ico_side_groups(P, Q):
    gs = []
    for n in (Q, P):
        if n in ('I', 'D', 'ID', 'tI', 'tD', 'RID'):
            gs.append(exact.rot_group_exact(n))
    return gs

def setup(P, Q, locals_):
    V = verts(P); N, H = facets(Q); A = N / H[:, None]
    L = np.max(np.linalg.norm(A, axis=1)) * np.max(np.linalg.norm(V, axis=1))
    Fstar = float(exact.Q5(Fr(locals_[0]['Fstar'][0]), Fr(locals_[0]['Fstar'][1])))
    GQ = [np.array([[float(c) for c in r] for r in g]) for g in exact.rot_group_exact(Q)]
    GP = [np.array([[float(c) for c in r] for r in g]) for g in exact.rot_group_exact(P)]
    uniq = {}
    for local in locals_:
        assert local['Fstar'] == locals_[0]['Fstar']
        Rstar = np.array([[float(exact.Q5(Fr(a), Fr(b))) for a, b in row] for row in local['R']])
        for g in GQ:
            for hh in GP:
                Rc = g @ Rstar @ hh
                uniq[tuple(np.round(Rc, 6).reshape(-1))] = Rc
    copies = list(uniq.values())
    qcop = np.array([exact.quat_of_rot(Rc) for Rc in copies])
    # symmetry quaternions w (icosahedral side only), excluding +-identity
    W = []
    for G in ico_side_groups(P, Q):
        for g in G:
            q = exact.quat_of_rot(g)
            if abs(abs(q[0]) - 1) < 1e-9: continue
            if not any(min(np.abs(q - w).max(), np.abs(q + w).max()) < 1e-9 for w in W):
                W.append(q)
    return V, A, L, Fstar, Rstar, qcop, np.array(W)

def run(P, Q, local, maxlevel=40, margin=1e-10, out=None, log=print):
    V, A, L, Fstar, Rstar, qcop, W = setup(P, Q, local)
    rho = min(l['rho_float'] for l in local)
    log(f'{P} in {Q}: F*={Fstar!r} rho={rho} L={L} copies={len(qcop)} |W|={len(W)}')
    leaves = []  # (chart, level, c0,c1,c2, type, info)
    t0 = time.time()
    stats = {}
    for chart in range(4):
        C = np.zeros((1, 3), dtype=np.int64); m = 0
        while len(C):
            if m > maxlevel: raise SystemExit('max level reached')
            X, h = centres(chart, m, C)
            n = len(C)
            typ = np.zeros(n, dtype=np.int8); info = np.full(n, -1, dtype=np.int64)
            # symmetry discard
            if len(W):
                free_idx = [k for k in range(4) if k != chart]
                dots = X @ W.T                       # n x |W|
                rad = h * np.abs(W[:, free_idx]).sum(1)  # |W|
                m0 = np.ones(n) if chart == 0 else np.abs(X[:, 0]) + h
                lo = dots - rad[None]; hi = dots + rad[None]
                ok = (lo > m0[:, None] + 1e-12) | (hi < -m0[:, None] - 1e-12)
                anyok = ok.any(1)
                typ[anyok] = 2; info[anyok] = ok.argmax(1)[anyok]
            # prune
            idx = np.where(typ == 0)[0]
            if len(idx):
                R, nrm = quat_to_R(X[idx])
                Cv = np.einsum('ja,nab,ib->nji', A, R, V).reshape(len(idx), -1)
                best = Cv.argmax(1); bv = Cv.max(1)
                eta = 2 * SQ3 * h * L / nrm
                ok = bv - eta > Fstar + margin
                typ[idx[ok]] = 1; info[idx[ok]] = best[ok]
            # local
            idx = np.where(typ == 0)[0]
            if len(idx):
                Xi = X[idx]; nrm = np.linalg.norm(Xi, axis=1); y = SQ3 * h / nrm
                good = y < 0.5
                dmax = np.zeros(len(idx)); arg = np.zeros(len(idx), dtype=np.int64)
                for s in range(0, len(qcop), 512):
                    D = np.abs((Xi / nrm[:, None]) @ qcop[s:s+512].T)
                    a = D.argmax(1); v = D.max(1)
                    upd = v > dmax; dmax[upd] = v[upd]; arg[upd] = a[upd] + s
                thc = 2 * np.arccos(np.minimum(1, dmax))
                delta = 2 * np.arcsin(np.minimum(y, 0.999)) * (1 + 1e-9)
                ok = good & (thc + delta < rho - 1e-9)
                typ[idx[ok]] = 3; info[idx[ok]] = arg[ok]
            for k in np.where(typ > 0)[0]:
                leaves.append((chart, m, int(C[k, 0]), int(C[k, 1]), int(C[k, 2]), int(typ[k]), int(info[k])))
            for tcode in (1, 2, 3):
                stats[(m, tcode)] = stats.get((m, tcode), 0) + int((typ == tcode).sum())
            rest = C[typ == 0]
            if len(rest) == 0: break
            if len(rest) > 300000:
                Xr, _ = centres(chart, m, rest[:5]); log('TOO MANY BOXES; sample centres: ' + repr((Xr / np.linalg.norm(Xr, axis=1)[:, None]).tolist()))
                raise SystemExit('too many boxes')
            # split
            off = np.array([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)], dtype=np.int64)
            C = (2 * rest[:, None, :] + off[None]).reshape(-1, 3); m += 1
            log(f'  chart {chart} level {m}: {len(C)} boxes to examine, leaves so far {len(leaves)}, {time.time()-t0:.1f}s')
    cnt = {t: sum(1 for l in leaves if l[5] == t) for t in (1, 2, 3)}
    log(f'done: {len(leaves)} leaves (P={cnt[1]}, S={cnt[2]}, L={cnt[3]}), max level {max(l[1] for l in leaves)}, {time.time()-t0:.1f}s')
    if out:
        np.save(out, np.array(leaves, dtype=np.int64))
    return leaves

if __name__ == '__main__':
    P, Q, lj, out = sys.argv[1:5]
    local = [json.load(open(f)) for f in lj.split(',')]
    run(P, Q, local, out=out)
