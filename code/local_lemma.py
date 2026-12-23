"""Exact attainment + local lemma at the optimum R* (centrally symmetric case, t = 0).

F(R) = max_{i,j} a_j . R v_i ;  s(R) = 1/F(R).
Lemma: for R = R* E(omega), |omega| = theta <= rho:
   a_j . R v_i >= c_k* + theta * g_k . u - 0.53 theta^2 |a_j||v_i|      (theta <= 1)
with g_k = v_i x (R*^T a_j), u = omega/theta.  If 0 lies in the interior of conv{g_k : k active} with
inradius >= gamma, then max_k g_k . u >= gamma, so F(R) >= F* + theta (gamma - 0.53 theta Lmax) > F*
for 0 < theta <= rho < gamma/(0.53 Lmax).  Everything below is exact in Q(sqrt5) except gamma and rho,
for which rational lower/upper bounds are derived exactly from gamma^2 in Q(sqrt5)."""
import sys, json, itertools
from fractions import Fraction as Fr
from exact import Q5, verts, facets, dot, cross, matvec, transpose, is_rotation, recognize_q5, ZERO

def q5_sqrt_lower(x, prec=10 ** 12):
    """rational r with r^2 <= x (x in Q(sqrt5), x>0), r close to sqrt(x)."""
    import math
    f = float(x); r = Fr(int(math.sqrt(f) * prec * (1 - 1e-9)), prec)
    while not (Q5(r * r) <= x): r = r * Fr(999, 1000)
    return r

def q5_sqrt_upper(x, prec=10 ** 12):
    import math
    f = float(x); r = Fr(int(math.sqrt(f) * prec * (1 + 1e-9)) + 1, prec)
    while not (Q5(r * r) >= x): r = r * Fr(1001, 1000)
    return r

def run(P, Q, Rf, out=None):
    V = verts(P); A = facets(Q)
    R = tuple(tuple(recognize_q5(c) for c in row) for row in Rf)
    assert is_rotation(R), 'R* not an exact rotation'
    C = [[dot(A[j], matvec(R, V[i])) for i in range(len(V))] for j in range(len(A))]
    Fstar = max((c for row in C for c in row), key=float)
    assert all(c <= Fstar for row in C for c in row)
    act = [(j, i) for j in range(len(A)) for i in range(len(V)) if C[j][i] == Fstar]
    gap = min(float(Fstar - c) for row in C for c in row if c != Fstar)
    RT = transpose(R)
    g = [cross(V[i], matvec(RT, A[j])) for (j, i) in act]
    # inradius of conv(g) about the origin: min over supporting planes of offset
    best = None; nfacets = 0
    for (p, q, r) in itertools.combinations(range(len(g)), 3):
        n = cross(tuple(g[q][k] - g[p][k] for k in range(3)), tuple(g[r][k] - g[p][k] for k in range(3)))
        if all(c == ZERO for c in n): continue
        d = dot(n, g[p])
        sides = [dot(n, x) - d for x in g]
        if all(s <= ZERO for s in sides):
            pass
        elif all(s >= ZERO for s in sides):
            n = tuple(-c for c in n); d = -d
        else:
            continue
        nfacets += 1
        if not (d > ZERO):
            raise SystemExit('origin not in interior of conv(g): first-order sharpness fails')
        g2 = d * d / dot(n, n)       # squared distance from 0 to this supporting plane
        if best is None or g2 < best: best = g2
    gamma2 = best
    gamma_lo = q5_sqrt_lower(gamma2)
    L2 = max((dot(A[j], A[j]) * dot(V[i], V[i]) for (j, i) in act), key=float)
    L_hi = q5_sqrt_upper(L2)
    rho_max = gamma_lo / (Fr(53, 100) * L_hi)
    rho = min(Fr(1), Fr(int(rho_max * 10 ** 6 * Fr(99, 100)), 10 ** 6))
    assert 0 < rho < rho_max and rho <= 1
    res = dict(P=P, Q=Q, Fstar=[str(Fstar.a), str(Fstar.b)],
               R=[[[str(c.a), str(c.b)] for c in row] for row in R],
               active=act, n_active=len(act), gap_to_next_pair=gap, gamma2=[str(gamma2.a), str(gamma2.b)],
               gamma_lo=str(gamma_lo), L_hi=str(L_hi), rho=str(rho), rho_float=float(rho), hull_facet_triples=nfacets,
               s_star=[str(Fstar.inv().a), str(Fstar.inv().b)], s_star_float=float(Fstar.inv()))
    print(json.dumps(res, indent=1))
    if out:
        json.dump(res, open(out, 'w'), indent=1)
    return res

if __name__ == '__main__':
    P, Q = sys.argv[1], sys.argv[2]
    Rf = json.loads(sys.argv[3])
    run(P, Q, Rf, sys.argv[4] if len(sys.argv) > 4 else None)
