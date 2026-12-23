"""Floating-point branch and bound for P inside Q when translations matter (T in I, D in T).
s(R) = max { s : s a_j.R v_i + a_j.t <= 1 for all i,j }.  On a box of rotations, a_j.R v_i >= c_ij(R_c) - eps_ij,
eps_ij = 2 sqrt3 h |a_j||v_i|/|x_c|, giving an LP relaxation; a dual vector lambda >= 0 is stored as certificate:
   s <= (sum lambda + |sum lambda_k a_k|_1 * Tb) / sum lambda_k c_lo_k   (Tb bounds |t|_inf).
Goal: show s(R) <= S_up for all R (rigorous upper bound), leaves re-checked exactly by verify_lp.py.
Same quaternion-chart boxes and symmetry discard as bnb.py.  Data (ordering!) taken from verify.py."""
import numpy as np, sys, json, time
from fractions import Fraction as Fr
from scipy.optimize import linprog
import verify as X
from bnb import quat_to_R, centres
from exact import quat_of_rot

SQ3 = 3 ** 0.5

def data(P, Q):
    VP = X.vertices(P); VQ = X.vertices(Q)
    A = [a for a, _ in X.facets_of(VQ)]
    V = np.array([[X.kf(c) for c in v] for v in VP]); A = np.array([[X.kf(c) for c in a] for a in A])
    assert np.abs(V.mean(0)).max() < 1e-12
    Tb = np.abs(np.array([[X.kf(c) for c in v] for v in VQ])).max()
    GP = [np.array([[X.kf(c) for c in r] for r in g]) for g in X.rot_group(VP)]
    GQ = [np.array([[X.kf(c) for c in r] for r in g]) for g in X.rot_group(VQ)]
    return V, A, Tb, GP, GQ

def full_sym(name):
    """all orthogonal matrices (proper and improper) mapping the vertex set of `name` (verify.py coordinates) to itself"""
    V = np.array([[X.kf(c) for c in v] for v in X.vertices(name)])
    out = []
    for G in (X.rot_group(X.vertices(name)),):
        for g in G:
            Mg = np.array([[X.kf(c) for c in r] for r in g])
            for sgn in (1, -1):
                for refl in (np.eye(3), np.array([[0., 1., 0.], [1., 0., 0.], [0., 0., 1.]])):
                    M = Mg @ refl if sgn == 1 else -Mg @ refl
                    W = V @ M.T
                    if all(np.min(np.linalg.norm(V - w, axis=1)) < 1e-9 for w in W) and not any(np.allclose(M, o) for o in out):
                        out.append(M)
    # close under products
    changed = True
    while changed:
        changed = False
        for a in list(out):
            for b in list(out):
                M = a @ b
                if not any(np.allclose(M, o) for o in out): out.append(M); changed = True
    return out

def lp_bound2(c, G, A, Lk, theta, nv):
    """second-order relaxation: variables (s, t, mu = s*omega); rows s(c_k - .53 theta^2 L_k) + g_k.mu + a_k.t <= 1,
    |mu_i| <= s theta.  Returns value and lambda on the main rows."""
    nf = A.shape[0]; n = nf * nv
    M = np.zeros((n + 6, 7))
    M[:n, 0] = (c - 0.53 * theta ** 2 * Lk).reshape(-1)
    M[:n, 1:4] = np.repeat(A, nv, axis=0)
    M[:n, 4:7] = G.reshape(-1, 3)
    for i in range(3):
        M[n + 2 * i, 0] = -theta; M[n + 2 * i, 4 + i] = 1
        M[n + 2 * i + 1, 0] = -theta; M[n + 2 * i + 1, 4 + i] = -1
    b = np.concatenate([np.ones(n), np.zeros(6)])
    r = linprog([-1, 0, 0, 0, 0, 0, 0], A_ub=M, b_ub=b, bounds=[(0, None)] + [(None, None)] * 6, method='highs')
    if r.status != 0: return np.inf, None
    return -r.fun, -r.ineqlin.marginals[:n]

def cert_value2(lam, c, G, A, Lk, theta, Tb):
    lam = np.maximum(lam, 0); nv = c.shape[1]
    D = (lam * (c - 0.53 * theta ** 2 * Lk).reshape(-1)).sum() - theta * np.linalg.norm((lam[:, None] * G.reshape(-1, 3)).sum(0))
    res = (lam[:, None] * np.repeat(A, nv, axis=0)).sum(0)
    if D <= 0: return np.inf
    return (lam.sum() + np.abs(res).sum() * Tb) / D

def lp_bound(cl, A, nv):
    """cl: (nf, nv) lower bounds of a_j.R v_i. returns (value, lambda over pairs flattened j*nv+i)."""
    nf = A.shape[0]
    M = np.zeros((nf * nv, 4)); M[:, 0] = cl.reshape(-1); M[:, 1:] = np.repeat(A, nv, axis=0)
    r = linprog([-1, 0, 0, 0], A_ub=M, b_ub=np.ones(nf * nv), bounds=[(0, None)] + [(None, None)] * 3, method='highs')
    if r.status != 0: return np.inf, None
    lam = -r.ineqlin.marginals
    return -r.fun, lam

def cert_value(lam, cl, A, Tb):
    lam = np.maximum(lam, 0)
    D = (lam * cl.reshape(-1)).sum()
    nv = cl.shape[1]
    res = (lam[:, None] * np.repeat(A, nv, axis=0)).sum(0)
    if D <= 0: return np.inf
    return (lam.sum() + np.abs(res).sum() * Tb) / D

def run(P, Q, S_up, out, maxlevel=45, log=print, maxboxes=400000, excl=None):
    V, A, Tb, GP, GQ = data(P, Q)
    qcop = None
    if excl is not None:   # (rotation matrix Rt, radius delta): boxes inside a ball around g Rt h are excluded
        Rt, delta = excl
        cop = {}
        # improper symmetries too: for sigma in Sym(Q), tau in Sym(P) with det = +1 overall, s(sigma R tau) = s(R)
        SQ = full_sym(Q); SP = full_sym(P)
        for g in SQ:
            for hh in SP:
                M = g @ Rt @ hh
                if np.linalg.det(M) > 0: cop[tuple(np.round(M, 7).reshape(-1))] = M
        qcop = np.array([quat_of_rot(M) for M in cop.values()])
        log(f'exclusion balls: {len(qcop)} copies, radius {delta}')
    nv = len(V)
    L = np.linalg.norm(A, axis=1)[:, None] * np.linalg.norm(V, axis=1)[None, :]
    W = []
    for G, nm in ((GQ, Q), (GP, P)):
        for g in G:
            q = quat_of_rot(g)
            if abs(abs(q[0]) - 1) < 1e-9: continue
            if not any(min(np.abs(q - w).max(), np.abs(q + w).max()) < 1e-9 for w in W): W.append(q)
    W = np.array(W)
    log(f'{P} in {Q}: S_up={S_up!r}, |W|={len(W)}, Tb={Tb}')
    leaves = []; certs = []; t0 = time.time(); nlp = 0
    for chart in range(4):
        C = np.zeros((1, 3), dtype=np.int64); m = 0
        parent_lam = [None]
        while len(C):
            if m > maxlevel: raise SystemExit('max level')
            Xc, h = centres(chart, m, C); n = len(C)
            typ = np.zeros(n, dtype=np.int8)
            if len(W):
                free_idx = [k for k in range(4) if k != chart]
                dots = Xc @ W.T; rad = h * np.abs(W[:, free_idx]).sum(1)
                m0 = np.ones(n) if chart == 0 else np.abs(Xc[:, 0]) + h
                ok = ((dots - rad[None] > m0[:, None] + 1e-12) | (dots + rad[None] < -m0[:, None] - 1e-12)).any(1)
                typ[ok] = 2
            if qcop is not None:
                idx = np.where(typ == 0)[0]
                Xi = Xc[idx]; nr = np.linalg.norm(Xi, axis=1); yy = SQ3 * h / nr
                Dm = np.abs((Xi / nr[:, None]) @ qcop.T).max(1)
                thc = 2 * np.arccos(np.minimum(1, Dm))
                ok = (yy < 0.4) & (thc + 2 * yy / np.sqrt(1 - yy * yy) * (1 + 1e-9) < delta * (1 - 1e-6))
                typ[idx[ok]] = 3
            R, nrm = quat_to_R(Xc)
            newlam = [None] * n
            for k in np.where(typ == 0)[0]:
                y = SQ3 * h / nrm[k]
                if y >= 0.4: continue
                theta = 2 * y / np.sqrt(1 - y * y)
                c = A @ R[k] @ V.T                                  # (nf, nv)
                RtA = A @ R[k]                                      # rows = R^T a_j
                G = np.cross(V[None, :, :], RtA[:, None, :])        # g_ji = v_i x R^T a_j
                lamk = None
                pl = parent_lam[k] if k < len(parent_lam) else None
                if pl is not None and not isinstance(pl, tuple) and cert_value2(pl, c, G, A, L, theta, Tb) < S_up * (1 - 1e-13):
                    lamk = pl
                else:
                    val, lam = lp_bound2(c, G, A, L, theta, nv); nlp += 1
                    if val < S_up * (1 - 1e-13) and lam is not None:
                        lam2 = np.where(lam > 1e-12 * lam.max(), lam, 0)
                        if cert_value2(lam2, c, G, A, L, theta, Tb) < S_up * (1 - 1e-13): lamk = lam2
                    if lamk is None and lam is not None: newlam[k] = lam
                if lamk is not None:
                    typ[k] = 1
                    nz = np.nonzero(lamk)[0]
                    certs.append((len(leaves) + int((typ[:k] > 0).sum()) * 0, nz.tolist(), lamk[nz].tolist()))
                    newlam[k] = ('LEAF', nz, lamk[nz])
            # record leaves in order
            for k in np.where(typ > 0)[0]:
                rec = [chart, m, int(C[k, 0]), int(C[k, 1]), int(C[k, 2]), int(typ[k])]
                if typ[k] == 1:
                    _, nz, lv = newlam[k]; rec.append([nz.tolist(), lv.tolist()])
                leaves.append(rec)
            rest_idx = np.where(typ == 0)[0]
            if len(rest_idx) == 0: break
            if len(rest_idx) * 8 > maxboxes:
                Xr = Xc[rest_idx[:5]]; log('TOO MANY BOXES; sample: ' + repr((Xr / np.linalg.norm(Xr, axis=1)[:, None]).tolist()))
                raise SystemExit('too many boxes')
            off = np.array([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)], dtype=np.int64)
            C = (2 * C[rest_idx][:, None, :] + off[None]).reshape(-1, 3)
            parent_lam = [newlam[k] for k in rest_idx for _ in range(8)]
            m += 1
            log(f'  chart {chart} level {m}: {len(C)} boxes, leaves {len(leaves)}, LPs {nlp}, {time.time()-t0:.0f}s')
    log(f'done: {len(leaves)} leaves, max level {max(l[1] for l in leaves)}, LPs {nlp}, {time.time()-t0:.0f}s')
    json.dump(dict(P=P, Q=Q, S_up=repr(S_up), leaves=leaves, excl_delta=(repr(excl[1]) if excl else None)), open(out, 'w'))

if __name__ == '__main__':
    P, Q, S, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    excl = None
    if len(sys.argv) > 6:   # lower.json delta : exclude balls around the copies of its rotation
        lo = json.load(open(sys.argv[5])); qq = [float(Fr(c)) for c in lo['quat']]
        Rt = quat_to_R(np.array([qq]))[0][0]
        excl = (Rt, float(sys.argv[6]))
    run(P, Q, S, out, excl=excl)
