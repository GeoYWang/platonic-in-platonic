> **Prior-work check (2026-12-23).** The `alejandrozu/platonic-packing` community proves optimal packings of n >= 2 copies (e.g. two tetrahedra in an icosahedron); its reports cite Firsching (2018) for the single-copy case n = 1 only as a reference and claim no n = 1 proof. Web and GitHub issue/PR searches found no proof of the six cases below.

# Largest Platonic solid inside another: Croft's six open cases

Date: 2026-12-22 (worker session, about 19:57–22:00 UTC). Folder: `open-problems/platonic-in-platonic/`.
Nothing here has been posted, submitted or shared anywhere.

## 1. Result

Problem (Croft 1980): for regular polyhedra P and Q, find the largest similar copy of P (any rotation, translation, scale)
contained in Q. Answer is the ratio edge(P)/edge(Q) of the largest copy, with edge(Q) = 1.
Croft found 14 of the 20 non-trivial pairs. The other six were computed **numerically only** by Firsching
(arXiv:1407.0683, also in Experimental Mathematics), who writes that his calculations "do not prove optimality but provide putatively
optimal results".

**Theorem (computer-assisted, exact arithmetic).** The largest copies are:

| P in Q | maximal edge ratio | decimal | status here |
|---|---|---|---|
| dodecahedron in icosahedron | (15 − √5)/22 | 0.5801787282954641 | **proved exactly**; optimum unique up to symmetry |
| icosahedron in dodecahedron | (3 + √5)/4 = 1 + 1/(2φ) | 1.3090169943749474 | **proved exactly**; unique up to symmetry |
| cube in icosahedron | (5 + 7√5)/22 | 0.9387489019317513 | **proved exactly**; unique up to symmetry |
| dodecahedron in octahedron | (25√2 − 9√10)/22 | 0.3134018235369074 | **proved exactly**; unique up to symmetry |
| tetrahedron in icosahedron | in [1.3474428503312, 1.3474428503581] | 1.347442850331196 (numerical) | **rigorous bracket**, width 2.7·10⁻¹¹; optimum localised |
| dodecahedron in tetrahedron | in [0.1626315802186, 0.1626315802219] | 0.162631580218613 (numerical) | **rigorous bracket**, width 3.3·10⁻¹²; optimum localised |

"Optimum localised": every optimal rotation lies within 0.001 rad of one of the 1440 images σR̃τ of the explicit
rotation R̃ (σ, τ symmetries of Q and P including reflections, det σRτ = +1). So for T⊂I and D⊂T the optimal
placement is unique up to symmetry *to within 10⁻³ rad*; exact uniqueness inside that ball is not proved.

All values agree with Firsching's numbers (0.58017873, 1.3090170, 0.93874890, 0.31340182, 1.3474429, 0.16263158).
So the first four of his six "putatively optimal" values are now theorems, and the last two are confirmed to
about 11 significant digits. For the last two, Firsching identified the values as roots of polynomials of degree 32
and 16; we did not prove that the optimum equals those algebraic numbers (only the bracket).

Rigour:
- Lower bounds: explicit placements checked exactly (exact Q(√5) arithmetic for the four exact cases; a rational
  rotation, rational translation and rational scale for T⊂I and D⊂T).
- Upper bounds: branch and bound over all rotations (quaternion cube charts), each leaf re-checked by an exact
  standard-library checker (`code/verify.py`, `code/verify_lp.py`) that builds the solids, facets and rotation
  groups itself by exact enumeration. Local lemma at the optimum (exact Q(√5)) for the four exact cases.
- Not formalised in Lean. The checkers are our own Python (~250 and ~130 lines) plus the Q(√5) arithmetic in verify.py.

## 2. Literature status (checked 2026-12-22)

- H. T. Croft, *On maximal regular polyhedra inscribed in a regular polyhedron*, Proc. London Math. Soc. (1980)
  (bibliographic details from memory, as cited by Firsching; paper not re-read): optimal pairs for 14 of the 20 non-trivial cases.
- M. Firsching, *Computing maximal copies of polytopes contained in a polytope*, arXiv:1407.0683 (latest version 2018),
  also published in Experimental Mathematics: the six remaining cases solved numerically (SCIP to 10⁻¹⁰, values recognised
  by integer relation); explicitly not proofs (three unproved assumptions listed).
- J. M. Parks, *Max/Min Puzzles in Geometry IV*, arXiv:2505.03744 (Apr 2025): constructions for the smallest
  tetrahedron around other solids; cites Croft/Firsching; no optimality proofs for these cases.
- Blog "Nested Platonic Solids: From Kepler to the 2026 Joint Mathematics Meeting" (papercraftetc.blogspot.com,
  Jan 2026): uses Firsching's ratios, mentions no proofs.
- B. Z. Cynamon, *Optimal unrestricted containment of one regular polygon in another*, Zenodo 23824216
  (30 Oct 2026): settles the **2-D** analogue (Dilworth–Mane conjecture, all pairs of regular polygons). Does not
  touch the 3-D cases. Shows the family is getting attention now.
- Web searches (several wordings, 2026-12-22) found no proof of any of the six 3-D cases, no GitHub project, and
  the problem is not on Tao's optimisation-constants list, the FrontierMath list, or MinMax Arena's problem list.

## 3. Method

**Reduction.** Q = {x : a_j·x ≤ 1}, P with vertices v_i (centroid 0). For a rotation R,
s(R) = max{s : s a_j·R v_i + a_j·t ≤ 1 ∀ i,j for some t} (an LP in s, t).
If P and Q are both centrally symmetric (C, O, D, I), t = 0 is optimal (average the placement with its point
reflection), so s(R) = 1/F(R) with F(R) = max_{i,j} a_j·R v_i. This covers four of the six cases.
Symmetry: s(gRh) = s(R) for g in Rot(Q), h in Rot(P).

**Branch and bound.** Rotations as quaternions x on the four faces x_k = 1 of the cube [−1,1]⁴ (covers
S³/±1); R(x) = M(x)/|x|² is a rational matrix at rational x. On a dyadic box with centre x_c and half width h,
every rotation is within angle 2α of R(x_c), sin α ≤ √3 h/|x_c|, so |a·R v − a·R_c v| ≤ 2√3 h |a||v|/|x_c|.
Leaf types:
1. *pruned*: some pair has a_j·R_c v_i − 2√3h|a||v|/|x_c| > F* (checked exactly by squaring, all in Q(√5));
2. *symmetry*: some symmetry quaternion w has |⟨x,w⟩| > |x₀| on the whole box (then a symmetric copy of every
   rotation in the box has larger |Re|, and the copy with maximal |Re| lies in a non-discarded box);
3. *local*: the box lies in the geodesic ball of radius ρ around a symmetric copy g R* h of the optimum
   (checked with exact cos of the centre angle and rational bounds for arcsin and cos).

**Local lemma (exact).** For R = R* exp(ω), θ = |ω| ≤ 1: a_j·R v_i ≥ c_k* + θ g_k·u − 0.53 θ²|a||v| with
g_k = v_i × R*ᵀa_j. The rotation R* has entries in Q(√5) in all four cases. If 0 is interior to conv{g_k : k active}
with inradius γ, then F(R) > F* for 0 < θ ≤ ρ < γ/(0.53 L). γ² is computed exactly (Q(√5)) from the facets of the
hull of the g_k. Values: D⊂I 30 active pairs, ρ = 0.4046; I⊂D 12 pairs, ρ = 0.4823; C⊂I and D⊂O 12 pairs,
ρ = 0.1343. Because all leaf tests are strict, every optimal rotation is in the orbit of R*: the optimum is unique
up to the symmetries of P and Q (orbit sizes 360, 300, 720, 720 rotations).

**Translation cases (T⊂I, D⊂T).** Same boxes; on a box with angle bound θ, a second-order relaxation:
for multipliers λ ≥ 0,
s ≤ (Σλ_k + |Σλ_k a_k|₁·T_b) / (Σλ_k (c_k − 0.53θ²L_k) − θ|Σλ_k g_k|₂),
c_k, g_k at the box centre, T_b ≥ |t|_∞ (the centroid of the placed P lies in Q). λ comes from an LP (HiGHS);
the checker recomputes the bound exactly in Q(√5) (rational upper bounds for square roots, verified by squaring).
Without a local lemma this gives s ≤ S_up with S_up = (explicit lower bound)·(1 + 2·10⁻¹¹).
Localisation run: S_up set just *below* the explicit lower bound and boxes inside the 10⁻³-ball around any image
σR̃τ excluded (exact ball test). Here reflections matter: T is not centrally symmetric, so σRτ with σ = −I ∈ Sym(I)
and τ a reflection of T gives optima outside the rotation-group orbit; a first run that used only rotations did not
terminate, which is how this was noticed.

**Numbers.**

| case | leaves | max depth | B&B time | exact check time |
|---|---|---|---|---|
| D⊂I | 5,912 | 6 | 0.2 s | 14 s |
| I⊂D | 2,888 | 6 | <0.1 s | 5 s |
| C⊂I | 48,584 | 10 | 1 s | 34 s |
| D⊂O | 48,584 | 10 | 1 s | 41 s |
| T⊂I | 14,508 | 19 | 27 s (10,916 LPs) | 26 s |
| D⊂T | 15,516 | 20 | 28 s (10,372 LPs) | 28 s |
| T⊂I localisation | 9,384 | 13 | 16 s | 17 s |
| D⊂T localisation | 10,560 | 13 | 19 s | 17 s |

(C⊂I and D⊂O are polar duals of each other: sRC ⊆ I ⟺ I° ⊆ (1/s) R C°, so they are the same problem; both were
checked anyway.)

**Tamper tests** (`logs/tamper_tests.log`): ρ larger than the lemma allows → rejected; a fake "optimum" (identity
rotation) → rejected (no local lemma); one leaf removed → tiling check fails; T⊂I with S_up below the true value →
a leaf certificate fails.

## 4. What did not work / pitfalls

- First version of `solids.py` had the dodecahedron in the wrong orientation relative to the icosahedron (cyclic
  permutations of (0, 1/φ, φ) instead of (0, φ, 1/φ)), so "facets" of D and I were wrong. Caught by comparing with
  scipy's convex hull before any result was recorded; all results above use corrected data, and the checker builds
  facets itself by exact enumeration (D is built as the polar of I there).
- A first-order (Lipschitz) LP relaxation for the translation cases blew up (≈200k boxes at depth 8); the second-order
  relaxation with variables μ = sω fixed it.
- In the LP checker, float evaluation of a + b√5 with near-cancelling a, b made a square-root bound loop; fixed by
  evaluating with a 60-digit rational √5.
- Float LP values from HiGHS overshoot by up to ~5·10⁻⁸ (feasibility tolerance); only exact checks are used for claims.

## 5. Candidates evaluated and dropped (2026-12-22)

- Biggest little polygon (max area, unit diameter), n = 14: open (Bingane–Mossinghoff, J. Glob. Optim. 2024);
  also n = 10, 12 were only numerically certified by Henrion–Messine (arXiv:1103.4456). Dropped: it is an active
  problem on MinMax Arena, an AI-agent competition site (record set 2026-12-08 by an AI entrant).
- Maximum-volume polyhedron with 9 vertices in the sphere: solved (arXiv:2608.04392, Aug 2026; 4-D version
  arXiv:2611.10078, Nov 2026). Dropped.
- Kusner's conjecture for ℓ₁ (equilateral sets, d = 5): open, but active (Ge–Xu–Zhou arXiv:2606.03987, Jun 2026)
  and the ℓ₁ search space is too big for one core. Dropped.
- Largest regular simplex in the 4-cube (no Hadamard matrix of order 5): unclear status; a 2026 Zenodo/GitHub
  series on simplices in the 4-cube (Shmalo) works next to it. Dropped as crowded/unclear.
- Circle packing / covering / point spreading / Heilbronn / Thomson-type: all on MinMax Arena or AI-targeted lists.

## 6. Next steps

- Exact values for T⊂I and D⊂T: needs the degree-32/16 algebraic optimum and an exact local lemma in that number
  field, or interval Newton/Krawczyk on the active system inside the 10⁻³-balls plus an interval sharpness bound
  (this would give the value to any number of digits and exact uniqueness, but not the minimal polynomial).
- The same code proves pairs among Archimedean solids in Q(√5) (icosahedral family) almost unchanged; Firsching's
  Archimedean tables are numerical only.
- A Lean proof is possible in principle (finite certificate checking in Q(√5)), not attempted.
- A short note for Firsching / Croft's problem could be drafted from `DRAFT_note.md`.

## 7. Files

- `code/solids.py`, `code/numeric.py`, `code/numeric_cs.py`, `code/refine.py`, `code/refine_lp.py`: numerics.
- `code/exact.py` (Q(√5) data for the search), `code/local_lemma.py` (exact attainment + local lemma),
  `code/bnb.py` (search, centrally symmetric), `code/bnb_lp.py` (search, translation cases).
- `code/verify.py`, `code/verify_lp.py`: independent exact checkers (run: `python3 verify.py D I ../logs/leaves_DI.npy ../logs/local_DI.json`;
  `python3 verify_lp.py T I ../logs/leaves_TI_tight.json ../logs/lower_TI.json`).
- `logs/local_*.json` (optima R*, F*, ρ), `logs/leaves_*.npy|json` (certificates), `logs/lower_*.json` (explicit
  placements), `logs/verify_*.log` (all PASS), `logs/tamper_tests.log`, `logs/SHA256SUMS`.
  `leaves_TI.json`/`leaves_DT.json` and their logs are the earlier, looser brackets (width ~5·10⁻⁹); the `_tight`
  files give the brackets in §1; the `_loc` files give the localisation (run: `python3 verify_lp.py T I
  ../logs/leaves_TI_loc.json ../logs/lower_TI.json 1/1000`).
