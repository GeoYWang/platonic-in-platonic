"""Exact arithmetic in Q(sqrt5) and exact data for centrally symmetric Platonic solids.
Numbers a + b*sqrt5 with a, b Fractions.  Independent of the floating-point search code."""
from fractions import Fraction as Fr
import itertools

class Q5:
    __slots__ = ('a', 'b')
    def __init__(self, a, b=0):
        self.a = Fr(a); self.b = Fr(b)
    def __add__(s, o):
        o = o if isinstance(o, Q5) else Q5(o); return Q5(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return Q5(-s.a, -s.b)
    def __sub__(s, o):
        o = o if isinstance(o, Q5) else Q5(o); return Q5(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o):
        if not isinstance(o, Q5):
            o = Fr(o); return Q5(s.a * o, s.b * o)
        return Q5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def conj(s): return Q5(s.a, -s.b)
    def inv(s):
        n = s.a * s.a - 5 * s.b * s.b
        return Q5(s.a / n, -s.b / n)
    def __truediv__(s, o):
        if not isinstance(o, Q5):
            o = Fr(o); return Q5(s.a / o, s.b / o)
        return s * o.inv()
    def sign(s):
        a, b = s.a, s.b
        sa = (a > 0) - (a < 0); sb = (b > 0) - (b < 0)
        if sa == 0: return sb
        if sb == 0 or sa == sb: return sa
        # opposite signs: compare a^2 with 5 b^2
        d = a * a - 5 * b * b
        return sa if d > 0 else (sb if d < 0 else 0)
    def __eq__(s, o):
        o = o if isinstance(o, Q5) else Q5(o); return s.a == o.a and s.b == o.b
    def __hash__(s): return hash((s.a, s.b))
    def __gt__(s, o): return (s - o).sign() > 0
    def __ge__(s, o): return (s - o).sign() >= 0
    def __lt__(s, o): return (s - o).sign() < 0
    def __le__(s, o): return (s - o).sign() <= 0
    def __float__(s): return float(s.a) + float(s.b) * 5 ** 0.5
    def __repr__(s): return f"({s.a}+{s.b}*sqrt5)"

PHI = Q5(Fr(1, 2), Fr(1, 2))
IPHI = PHI - 1            # 1/phi
ZERO, ONE = Q5(0), Q5(1)

def _signs(p):
    out = []
    for s in itertools.product([1, -1], repeat=3):
        v = tuple(p[k] * s[k] for k in range(3))
        if v not in out: out.append(v)
    return out

def _cyc(p):
    a, b, c = p; return [(a, b, c), (b, c, a), (c, a, b)]


ARCH = {   # Archimedean solids with icosahedral symmetry: generators, take all sign changes and cyclic (= even) permutations
    'ID': [((0, 0), (0, 0), (Fr(1, 2), Fr(1, 2))), ((Fr(1, 2), 0), (Fr(1, 4), Fr(1, 4)), (Fr(3, 4), Fr(1, 4)))],
    'tI': [((0, 0), (1, 0), (Fr(3, 2), Fr(3, 2))), ((1, 0), (Fr(5, 2), Fr(1, 2)), (1, 1)), ((Fr(1, 2), Fr(1, 2)), (2, 0), (2, 1))],
    'tD': [((0, 0), (Fr(-1, 2), Fr(1, 2)), (Fr(5, 2), Fr(1, 2))), ((Fr(-1, 2), Fr(1, 2)), (Fr(1, 2), Fr(1, 2)), (1, 1)), ((Fr(1, 2), Fr(1, 2)), (2, 0), (Fr(3, 2), Fr(1, 2)))],
    'RID': [((1, 0), (1, 0), (2, 1)), ((Fr(3, 2), Fr(1, 2)), (Fr(1, 2), Fr(1, 2)), (1, 1)), ((Fr(5, 2), Fr(1, 2)), (0, 0), (Fr(3, 2), Fr(1, 2)))],
    'tID': [((Fr(-1, 2), Fr(1, 2)), (Fr(-1, 2), Fr(1, 2)), (Fr(7, 2), Fr(1, 2))), ((-1, 1), (Fr(1, 2), Fr(1, 2)), (2, 1)),
            ((Fr(-1, 2), Fr(1, 2)), (Fr(3, 2), Fr(1, 2)), (Fr(1, 2), Fr(3, 2))), ((0, 1), (2, 0), (Fr(5, 2), Fr(1, 2))),
            ((Fr(1, 2), Fr(1, 2)), (3, 0), (1, 1))],
}

ARCH_SWAP = {'ID', 'tD', 'RID', 'tID'}   # orientation chosen so that the rotation group equals that of I

def verts(name):
    if name in ARCH:
        V = []
        for g in ARCH[name]:
            p = tuple(Q5(a, b) for a, b in g)
            if name in ARCH_SWAP: p = (p[0], p[2], p[1])
            for q in _signs(p):
                for r in _cyc(q):
                    if r not in V: V.append(r)
        return V
    if name == 'C':
        V = _signs((ONE, ONE, ONE))
    elif name == 'O':
        V = []
        for k in range(3):
            for s in (1, -1):
                V.append(tuple(Q5(s) if i == k else ZERO for i in range(3)))
    elif name == 'I':
        V = []
        for p in _signs((ZERO, ONE, PHI)):
            for q in _cyc(p):
                if q not in V: V.append(q)
    elif name == 'D':
        V = _signs((ONE, ONE, ONE))
        for p in _signs((ZERO, PHI, IPHI)):
            for q in _cyc(p):
                if q not in V: V.append(q)
    else:
        raise ValueError(name)
    return V

def dot(u, v): return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

def facets(name):
    """Normals a_j with Q = {x : a_j . x <= 1} (exact)."""
    V = verts(name)
    if name in ARCH:
        return [tuple(c / d for c in n) for n, d in _hull_facets(V)]
    dual = {'C': 'O', 'O': 'C', 'I': 'D', 'D': 'I'}[name]
    N = verts(dual)
    A = []
    for n in N:
        h = max((dot(n, v) for v in V), key=float)
        # check max exactly
        for v in V: assert dot(n, v) <= h
        A.append(tuple(c / h for c in n))
    return A

def _hull_facets(V):
    import itertools as it
    F = []
    for p, q, r in it.combinations(range(len(V)), 3):
        a = tuple(V[q][k] - V[p][k] for k in range(3)); b = tuple(V[r][k] - V[p][k] for k in range(3))
        n = cross(a, b)
        if all(c == ZERO for c in n): continue
        d = dot(n, V[p]); side = [(dot(n, x) - d).sign() for x in V]
        if all(x <= 0 for x in side): pass
        elif all(x >= 0 for x in side): n = tuple(-c for c in n); d = -d
        else: continue
        key = tuple(c / d for c in n)
        if key not in [tuple(c / dd for c in nn) for nn, dd in F]: F.append((n, d))
    return F

def matvec(M, v): return tuple(dot(M[r], v) for r in range(3))
def matmul(A, B): return tuple(tuple(sum((A[r][k] * B[k][c] for k in range(3)), ZERO) for c in range(3)) for r in range(3))
def transpose(A): return tuple(tuple(A[c][r] for c in range(3)) for r in range(3))

def is_rotation(M):
    I = matmul(transpose(M), M)
    for r in range(3):
        for c in range(3):
            if I[r][c] != (ONE if r == c else ZERO): return False
    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    return det == ONE

def rot_group_exact(name):
    """All rotation matrices (exact, Q(sqrt5) entries) mapping verts(name) onto itself.
    Built by sending a fixed frame (two vertices + cross product) to every admissible image frame."""
    V = verts(name)
    Vs = set(V)
    a = V[0]
    b = next(v for v in V[1:] if any(c != ZERO for c in cross(a, v)))
    G = []
    ab = dot(a, b); aa = dot(a, a)
    for a2 in V:
        if dot(a2, a2) != aa: continue
        for b2 in V:
            if dot(a2, b2) != ab or dot(b2, b2) != dot(b, b): continue
            # R maps a->a2, b->b2, axb -> a2xb2 : R = B A^{-1}
            Am = [a, b, cross(a, b)]; Bm = [a2, b2, cross(a2, b2)]
            R = solve_frame(Am, Bm)
            if R is None or not is_rotation(R): continue
            if all(matvec(R, v) in Vs for v in V) and R not in G:
                G.append(R)
    return G

def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])

def solve_frame(Am, Bm):
    """R with R*Am[k] = Bm[k] for k=0,1,2 (columns). R = B * A^{-1}."""
    A = [[Am[c][r] for c in range(3)] for r in range(3)]  # columns are Am vectors
    B = [[Bm[c][r] for c in range(3)] for r in range(3)]
    # inverse of A via adjugate
    det = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
           + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
    if det == ZERO: return None
    cof = [[None] * 3 for _ in range(3)]
    for r in range(3):
        for c in range(3):
            m = [[A[i][j] for j in range(3) if j != c] for i in range(3) if i != r]
            cof[r][c] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * (1 if (r + c) % 2 == 0 else -1)
    Ainv = [[cof[c][r] / det for c in range(3)] for r in range(3)]
    return tuple(tuple(sum((B[r][k] * Ainv[k][c] for k in range(3)), ZERO) for c in range(3)) for r in range(3))

def quat_of_rot(R):
    """Unit quaternion (w,x,y,z) (float) of a rotation matrix given exactly; sign normalised."""
    import numpy as np
    M = np.array([[float(c) for c in row] for row in R])
    w = np.sqrt(max(0, 1 + np.trace(M))) / 2
    if w > 1e-6:
        x = (M[2, 1] - M[1, 2]) / (4 * w); y = (M[0, 2] - M[2, 0]) / (4 * w); z = (M[1, 0] - M[0, 1]) / (4 * w)
    else:
        x = np.sqrt(max(0, 1 + M[0, 0] - M[1, 1] - M[2, 2])) / 2
        if x > 1e-6:
            y = (M[0, 1] + M[1, 0]) / (4 * x); z = (M[0, 2] + M[2, 0]) / (4 * x); w = (M[2, 1] - M[1, 2]) / (4 * x)
        else:
            y = np.sqrt(max(0, 1 - M[0, 0] + M[1, 1] - M[2, 2])) / 2
            if y > 1e-6:
                z = (M[1, 2] + M[2, 1]) / (4 * y); w = (M[0, 2] - M[2, 0]) / (4 * y); x = (M[0, 1] + M[1, 0]) / (4 * y)
            else:
                z = 1.0; w = (M[1, 0] - M[0, 1]) / 4; x = (M[0, 2] + M[2, 0]) / 4; y = (M[1, 2] + M[2, 1]) / 4
    return np.array([w, x, y, z])

def recognize_q5(x, dens=(1, 2, 4, 5, 8, 10, 16, 20, 40, 80), tol=1e-12):
    s5 = 5 ** 0.5
    for d in dens:
        for b in range(-400, 401):
            a = round((x - b / d * s5) * d)
            if abs(a / d + b / d * s5 - x) < tol:
                return Q5(Fr(a, d), Fr(b, d))
    raise ValueError(x)

if __name__ == '__main__':
    for n in 'CODI':
        G = rot_group_exact(n)
        print(n, len(verts(n)), len(facets(n)), 'group order', len(G))
