"""Platonic solids: vertices and facet half-spaces (floating point), plus rotation groups.
Facets are returned as (n, h) with n.x <= h. Edge lengths returned too."""
import numpy as np, itertools
phi = (1 + 5 ** 0.5) / 2

def _cyc(p):
    a, b, c = p
    return [(a, b, c), (b, c, a), (c, a, b)]

def _signs(p):
    out = set()
    for s in itertools.product([1, -1], repeat=3):
        out.add(tuple(si * pi for si, pi in zip(s, p)))
    return list(out)

def verts(name):
    if name in ('ID', 'tI', 'tD', 'RID'):
        import exact
        return np.array([[float(c) for c in v] for v in exact.verts(name)])
    if name == 'T':
        V = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    elif name == 'C':
        V = _signs((1, 1, 1))
    elif name == 'O':
        V = [tuple(s * (i == k) for i in range(3)) for k in range(3) for s in (1, -1)]
    elif name == 'I':
        V = list({q for p in _signs((0, 1, phi)) for q in _cyc(p)})
    elif name == 'D':
        V = _signs((1, 1, 1)) + list({q for p in _signs((0, phi, 1 / phi)) for q in _cyc(p)})
    V = np.array(sorted(set(V)), dtype=float)
    return V

def dual_name(name):
    return {'T': 'T', 'C': 'O', 'O': 'C', 'I': 'D', 'D': 'I'}[name]

def facets(name):
    """facet normals = vertex directions of the dual (tetrahedron: negated)."""
    if name in ('ID', 'tI', 'tD', 'RID'):
        import exact
        A = np.array([[float(c) for c in a] for a in exact.facets(name)])
        return A, np.ones(len(A))
    V = verts(name)
    N = verts(dual_name(name))
    if name == 'T':
        N = -N
    H = []
    for n in N:
        h = max(V @ n)
        H.append(h)
    return N, np.array(H)

def edge(name):
    V = verts(name)
    d = np.linalg.norm(V[:, None] - V[None], axis=2)
    return d[d > 1e-9].min()

def rot_group(name, tol=1e-9):
    """All rotations mapping the vertex set to itself."""
    V = verts(name)
    # pick two non-parallel vertices
    a = V[0]
    for b in V[1:]:
        if np.linalg.norm(np.cross(a, b)) > 1e-6:
            break
    A = np.array([a, b, np.cross(a, b)]).T
    G = []
    for a2 in V:
        for b2 in V:
            if abs(a2 @ b2 - a @ b) > tol or abs(np.linalg.norm(a2) - np.linalg.norm(a)) > tol:
                continue
            B = np.array([a2, b2, np.cross(a2, b2)]).T
            R = B @ np.linalg.inv(A)
            if abs(np.linalg.det(R) - 1) > 1e-6:
                continue
            W = V @ R.T
            ok = all(np.min(np.linalg.norm(V - w, axis=1)) < 1e-7 for w in W)
            if ok and not any(np.allclose(R, R2) for R2 in G):
                G.append(R)
    return G

if __name__ == '__main__':
    for n in 'TCOID':
        N, H = facets(n)
        print(n, len(verts(n)), 'vertices', len(N), 'facets', 'edge', edge(n), 'group', len(rot_group(n)))
