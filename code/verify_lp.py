"""Exact checker (standard library + verify.py arithmetic) for the translation case (T in I, D in T):
  (a) lower bound: an explicit placement (rational rotation, rational t, rational s) satisfies every
      constraint s a_j.R v_i + a_j.t <= 1 exactly;
  (b) upper bound: every leaf of the branch and bound carries a certificate lambda with
      s <= (sum lambda + |sum lambda_k a_k|_1 Tb) / (sum lambda_k (c_k - 0.53 theta^2 L_k) - theta |sum lambda_k g_k|_2) <= S_up
      where c_k = a_j.R_c v_i, g_k = v_i x R_c^T a_j, theta >= angle between any rotation of the box and R_c,
      L_k >= |a_j||v_i|, Tb >= |t|_inf; or is discarded by symmetry (same test as verify.py).
Usage: python3 verify_lp.py P Q leaves.json lower.json"""
import sys, json, math, time, itertools
from fractions import Fraction as Fr
from verify import (K, kadd, ksub, kmul, kneg, kinv, ksign, kcmp, kf, kabs, Z, ONE, vdot, vsub, vcross, mvec, mT,
                    vertices, facets_of, rot_group, quat_of, rat_rot, sqrt_up, sqrt_lo)

def ksqrt_up(x):
    """rational r >= sqrt(x) for x in Q(sqrt5), x >= 0 (checked exactly)."""
    xa = x[0] + x[1] * SQRT5_HI     # accurate rational value (avoids float cancellation in a + b sqrt5)
    f = math.sqrt(max(float(xa), 0.0)) * (1 + 1e-9) + 1e-300
    r = Fr(f)                     # exact value of the float, slightly above sqrt(x)
    while kcmp(K(r * r), x) < 0: r = r * 2
    return r

SQRT5_HI = Fr(math.isqrt(5 * 10 ** 120), 10 ** 60)

def full_sym_exact(V):
    """all orthogonal maps (proper and improper) of the vertex set V, exact."""
    G = rot_group(V); Vs = set(V)
    cands = [tuple(tuple(K(-1) if i == j else Z for j in range(3)) for i in range(3)),            # -I
             ((Z, ONE, Z), (ONE, Z, Z), (Z, Z, ONE))]                                            # swap x,y
    imp = None
    for M in cands:
        if all(mvec(M, v) in Vs for v in V): imp = M; break
    out = list(G)
    if imp is not None:
        from verify import mmul
        for g in G:
            out.append(mmul(g, imp))
    return out

def main(P, Q, leaves_file, lower_file, delta=None):
    t0 = time.time()
    VP = vertices(P); VQ = vertices(Q); A = [a for a, _ in facets_of(VQ)]
    nv = len(VP)
    pairs = [(j, i) for j in range(len(A)) for i in range(nv)]
    assert all(c == Z for c in [kadd(kadd(kadd(Z, *[]) if False else Z, Z), Z)])
    cen = [sum((kf(v[k]) for v in VP)) for k in range(3)]; assert max(abs(c) for c in cen) < 1e-12
    cs = [Z, Z, Z]
    for v in VP: cs = [kadd(cs[k], v[k]) for k in range(3)]
    assert all(c == Z for c in cs), 'P must have vertex centroid 0'
    Tb = max((kabs(v[k]) for v in VQ for k in range(3)), key=kf)
    print(f'{P}: {nv} vertices; {Q}: {len(VQ)} vertices, {len(A)} facets; Tb = {kf(Tb)}')
    # (a) lower bound
    lo = json.load(open(lower_file))
    q = [Fr(c) for c in lo['quat']]; t = [Fr(c) for c in lo['t']]; s_lo = Fr(lo['s'])
    R, _ = rat_rot(q)
    for a in A:
        at = Z
        for k in range(3): at = kadd(at, kmul(a[k], K(t[k])))
        for v in VP:
            assert kcmp(kadd(kmul(K(s_lo), vdot(a, mvec(R, v))), at), ONE) <= 0
    print(f'lower bound placement verified exactly: s >= {s_lo} ~ {float(s_lo):.17f}')
    # (b) upper bound
    D = json.load(open(leaves_file)); S_up = Fr(D['S_up']) if '/' in D['S_up'] else Fr(float(D['S_up']))
    leaves = D['leaves']
    GP = rot_group(VP); GQ = rot_group(VQ)
    W = []
    for G in (GQ, GP):
        for Rg in G:
            w = quat_of(Rg); assert w is not None
            if w[1] == Z and w[2] == Z and w[3] == Z: continue
            if w not in W and tuple(kneg(c) for c in w) not in W: W.append(w)
    Wf = [[kf(c) for c in w] for w in W]
    print('groups', len(GP), len(GQ), 'symmetry quaternions', len(W))
    for chart in range(4):
        Ls = [tuple(l[1:5]) for l in leaves if l[0] == chart]
        S = set(Ls); assert len(S) == len(Ls)
        assert sum(Fr(1, 8 ** m) for (m, _, _, _) in Ls) == 1
        for (m, a, b, c) in Ls:
            while m > 0:
                m -= 1; a //= 2; b //= 2; c //= 2
                assert (m, a, b, c) not in S
    print(f'tiling OK: {len(leaves)} leaves')
    if delta is not None:
        from verify import mmul, det3
        assert S_up < s_lo, 'localisation mode needs S_up < s_lo'
        Rt, _ = rat_rot(q)
        SQf = full_sym_exact(VQ); SPf = full_sym_exact(VP)
        copies = []
        for g in SQf:
            for hh in SPf:
                M = mmul(mmul(g, Rt), hh)
                if det3(M) == ONE: copies.append(M)
        copies = list(dict.fromkeys(copies)); copf = [[[kf(c) for c in r] for r in M] for M in copies]
        print(f'localisation mode: delta = {delta}, symmetry orders {len(SQf)}, {len(SPf)}, {len(copies)} copies of the explicit rotation')
    Lup = {}
    for (j, i) in pairs: Lup[(j, i)] = ksqrt_up(kmul(vdot(A[j], A[j]), vdot(VP[i], VP[i])))
    cnt = [0, 0]
    for leaf in leaves:
        chart, m, c0, c1, c2, typ = leaf[:6]
        h = Fr(1, 2 ** m)
        free = [Fr(-1) + (2 * c + 1) * h for c in (c0, c1, c2)]
        xc = free[:chart] + [Fr(1)] + free[chart:]
        if typ == 1:
            nz, lv = leaf[6]
            Rc, n2 = rat_rot(xc); RcT = mT(Rc)
            yu = sqrt_up(3 * h * h / n2); assert yu < 1
            th = 2 * yu / sqrt_lo(1 - yu * yu); assert th <= 1
            Dn = Z; Gs = [Z, Z, Z]; res = [Z, Z, Z]; lsum = Fr(0)
            for idx, lam in zip(nz, lv):
                lam = max(Fr(0), Fr(lam).limit_denominator(10 ** 13))   # any lambda >= 0 is a valid multiplier (tiny negative LP noise -> 0)
                j, i = pairs[idx]
                c = vdot(A[j], mvec(Rc, VP[i]))
                g = vcross(VP[i], mvec(RcT, A[j]))
                Dn = kadd(Dn, kmul(K(lam), ksub(c, K(Fr(53, 100) * th * th * Lup[(j, i)]))))
                Gs = [kadd(Gs[k], kmul(K(lam), g[k])) for k in range(3)]
                res = [kadd(res[k], kmul(K(lam), A[j][k])) for k in range(3)]
                lsum += lam
            Gn = ksqrt_up(vdot(Gs, Gs))
            Dn = ksub(Dn, K(th * Gn))
            r1 = kadd(kadd(kabs(res[0]), kabs(res[1])), kabs(res[2]))
            lhs = kadd(K(lsum), kmul(r1, Tb))
            ok = ksign(Dn) > 0 and kcmp(lhs, kmul(K(S_up), Dn)) <= 0
            if not ok:
                print('FAIL prune leaf', leaf[:6]); return False
            cnt[0] += 1
        elif typ == 2:
            x0max = K(1) if chart == 0 else K(abs(xc[0]) + h)
            order = sorted(range(len(W)), key=lambda k: -abs(sum(xc[u] * Wf[k][u] for u in range(4))))
            done = False
            for k in order[:8]:
                w = W[k]; ctr = Z; rad = Z
                for u in range(4):
                    ctr = kadd(ctr, kmul(K(xc[u]), w[u]))
                    if u != chart: rad = kadd(rad, kmul(K(h), kabs(w[u])))
                if kcmp(ksub(ctr, rad), x0max) > 0 or kcmp(kadd(ctr, rad), kneg(x0max)) < 0:
                    done = True; break
            if not done:
                print('FAIL sym leaf', leaf[:6]); return False
            cnt[1] += 1
        elif typ == 3 and delta is not None:
            Rc, n2 = rat_rot(xc); Rcf = [[kf(c) for c in r] for r in Rc]
            yu = sqrt_up(3 * h * h / n2); ok = False
            if yu < Fr(1, 2):
                du = 2 * yu / sqrt_lo(1 - yu * yu); zz = delta - du
                if zz > 0:
                    Uc = 1 - zz * zz / 2 + zz ** 4 / 24
                    best = sorted(range(len(copies)), key=lambda k: -sum(Rcf[r][c] * copf[k][r][c] for r in range(3) for c in range(3)))
                    for k in best[:3]:
                        C = copies[k]; tr = Z
                        for r in range(3):
                            for c in range(3): tr = kadd(tr, kmul(Rc[r][c], C[r][c]))
                        if kcmp(kmul(ksub(tr, ONE), K(Fr(1, 2))), K(Uc)) >= 0: ok = True; break
            if not ok:
                print('FAIL exclusion leaf', leaf[:6]); return False
            cnt.append(1)
        else:
            print('unknown leaf type', leaf[:6]); return False
    print(f'all leaves verified: {cnt[0]} LP certificates, {cnt[1]} symmetry, {len(cnt) - 2} exclusion ({time.time()-t0:.1f}s)')
    if delta is not None:
        print(f'LOCALISATION: s(R) <= {float(S_up):.15f} < s_lo for every rotation R farther than {float(delta)} rad from all '
              f'{len(copies)} symmetric images of the explicit rotation; so every optimal rotation lies within {float(delta)} rad of one of them.')
        return True
    e2 = lambda V: min((vdot(vsub(a, b), vsub(a, b)) for a, b in itertools.combinations(V, 2)), key=kf)
    rat = kmul(e2(VP), kinv(e2(VQ)))
    lo2 = kmul(K(s_lo * s_lo), rat); hi2 = kmul(K(S_up * S_up), rat)
    assert s_lo <= S_up
    print(f'THEOREM: {float(s_lo):.15f} <= max scale <= {float(S_up):.15f}')
    print(f'edge ratio in [{math.sqrt(kf(lo2)):.13f}, {math.sqrt(kf(hi2)):.13f}]  (ratio^2 in [{kf(lo2):.15f}, {kf(hi2):.15f}])')
    return True

if __name__ == '__main__':
    d = Fr(sys.argv[5]) if len(sys.argv) > 5 else None
    ok = main(*sys.argv[1:5], delta=d); print('PASS' if ok else 'FAIL')
