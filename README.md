# The largest Platonic solid inside another: Croft's six remaining cases

For regular polyhedra P and Q, what is the largest similar copy of P (any rotation, translation and scale) contained
in Q? Croft (1980) solved 14 of the 20 non-trivial pairs. Firsching (arXiv:1407.0683; Experimental Mathematics)
computed the other six numerically and wrote that his results are "putatively optimal", not proofs.

**Theorem (computer-assisted, exact arithmetic).** With edge(Q) = 1, the largest copies of P have edge:

| P in Q | maximal edge | decimal | status |
|---|---|---|---|
| dodecahedron in icosahedron | (15 − √5)/22 | 0.5801787282954641 | proved exactly, optimum unique up to symmetry |
| icosahedron in dodecahedron | (3 + √5)/4 | 1.3090169943749474 | proved exactly, unique up to symmetry |
| cube in icosahedron | (5 + 7√5)/22 | 0.9387489019317513 | proved exactly, unique up to symmetry |
| dodecahedron in octahedron | (25√2 − 9√10)/22 | 0.3134018235369074 | proved exactly, unique up to symmetry |
| tetrahedron in icosahedron | in [1.3474428503312, 1.3474428503581] | 1.347442850331196 (numerical) | rigorous bracket of width 2.7·10⁻¹¹ |
| dodecahedron in tetrahedron | in [0.1626315802186, 0.1626315802219] | 0.162631580218613 (numerical) | rigorous bracket of width 3.3·10⁻¹² |

All six agree with Firsching's numbers. So four of his six values are now theorems, and the last two are confirmed to
about 11 significant digits. For the last two, every optimal rotation lies within 0.001 rad of one of the 1440
symmetric images of an explicit rotation; we do not prove that the optimum equals Firsching's algebraic numbers
(degrees 32 and 16). Not formalised in Lean; the checkers are our own Python (standard library only).

## Method

- **Reduction.** For a rotation R the best scale is an LP in the scale and the translation. When P and Q are both
  centrally symmetric (cube, octahedron, dodecahedron, icosahedron), the translation can be taken to be 0 and the best
  scale is 1/F(R), F(R) = max over facet normals a_j of Q and vertices v_i of P of a_j·R v_i.
- **Branch and bound over all rotations** (quaternions on the faces of the cube [−1,1]⁴, dyadic boxes). A box is a leaf
  if some pair (i,j) gives F > F* on the whole box (exact test in Q(√5)), if a symmetric copy of every rotation in the
  box lies elsewhere, or if the box lies in a small ball around a symmetric image of the optimum.
- **Local lemma (exact, Q(√5)).** Near the optimum R*, F grows to first order in every direction, because 0 lies
  inside the convex hull of the active gradients. This gives balls of radius 0.13–0.48 rad where R* is the strict
  maximum, hence uniqueness up to symmetry.
- **Translation cases** (tetrahedron in icosahedron, dodecahedron in tetrahedron): a second-order LP relaxation per box,
  with multipliers from HiGHS; the checker recomputes every bound exactly in Q(√5).
- **Independent exact checkers** `code/verify.py` and `code/verify_lp.py` build the solids, facets and rotation groups
  themselves by exact enumeration and re-check every leaf.

| case | leaves | exact check |
|---|---|---|
| dodecahedron in icosahedron | 5,912 | PASS (`logs/verify_DI.log`) |
| icosahedron in dodecahedron | 2,888 | PASS (`logs/verify_ID.log`) |
| cube in icosahedron | 48,584 | PASS (`logs/verify_CI.log`) |
| dodecahedron in octahedron | 48,584 | PASS (`logs/verify_DO.log`) |
| tetrahedron in icosahedron | 14,508 (+ 9,384 localisation) | PASS (`logs/verify_TI_tight.log`, `verify_TI_loc.log`) |
| dodecahedron in tetrahedron | 15,516 (+ 10,560 localisation) | PASS (`logs/verify_DT_tight.log`, `verify_DT_loc.log`) |

Tamper tests (`logs/tamper_tests.log`): a local radius larger than the lemma allows, a fake optimum, a missing leaf and a
target below the true value are all rejected.

## Running

The certificates are included (`logs/leaves_*`, `logs/local_*.json`, `logs/lower_*.json`, sha256 in `logs/SHA256SUMS`).
Each check takes under a minute and needs only Python 3:

```
cd code
python3 verify.py D I ../logs/leaves_DI.npy ../logs/local_DI.json
python3 verify.py I D ../logs/leaves_ID.npy ../logs/local_ID.json
python3 verify.py C I ../logs/leaves_CI.npy ../logs/local_CI.json
python3 verify.py D O ../logs/leaves_DO.npy ../logs/local_DO.json
python3 verify_lp.py T I ../logs/leaves_TI_tight.json ../logs/lower_TI.json
python3 verify_lp.py D T ../logs/leaves_DT_tight.json ../logs/lower_DT.json
python3 verify_lp.py T I ../logs/leaves_TI_loc.json ../logs/lower_TI.json 1/1000
python3 verify_lp.py D T ../logs/leaves_DT_loc.json ../logs/lower_DT.json 1/1000
```

The search (`code/bnb.py`, `code/bnb_lp.py`) needs numpy and scipy. `leaves_TI.json` and `leaves_DT.json` are earlier,
looser brackets (width about 5·10⁻⁹), kept for the record.

## Notes and references

- `REPORT.md` is the full research log (method, numbers, pitfalls, candidates that were dropped).
- H. T. Croft, *On maximal regular polyhedra inscribed in a regular polyhedron*, Proc. London Math. Soc. (1980).
- M. Firsching, *Computing maximal copies of polytopes contained in a polytope*, arXiv:1407.0683 (2018 version), Experimental Mathematics.
- Prior work checked on 2026-12-23: the [platonic-packing](https://github.com/alejandrozu/platonic-packing) project proves
  optimal packings of two or more copies and cites Firsching for the single-copy case without a proof; web and GitHub
  issue/PR searches found no proof of these six cases.

License: MIT (see `LICENSE`). 