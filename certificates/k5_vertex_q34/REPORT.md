# Rank k = 5: vertex-omission test for q = 3 and q = 4 exterior facets

## Result

For a minimal counterexample to S_5(M) <= m + 10 of reduced dimension d, the exact
vertex-cut inertia/occupation test, carried to three and four exterior facets, gives:

| exterior facets q | test excludes a vertex with q exterior facets | first dimension where the test fails | failing datum |
|---|---|---|---|
| 1 | 6 <= d <= 14 (previous pillar) | 15 | |
| 2 | 6 <= d <= 13 (previous pillar) | 14 | |
| 3 | **6 <= d <= 12** | 13 | triple, slope 4: charge 769/256 > 768/256 |
| 4 | **6 <= d <= 10** | 11 | quadruple, slope 3: charge 1283/256 > 1280/256 |

Therefore, in the stated ranges:

* every vertex misses at least **4** facets (q <= 3 excluded) for **6 <= d <= 12**;
* every vertex misses at least **5** facets (q <= 4 excluded) for **6 <= d <= 10**.

Both ranges are sharp for this test: at the next dimension an explicit realizable exterior
configuration exceeds its slope budget (by 1/256 for q = 3, by 3/256 for q = 4), and the
witness is re-derived from an explicit chain complex and re-evaluated (`CONFIRMED` in
`verification.txt`). The ranges are unchanged under the cruder uniform bound e = d + q
(sensitivity block of `verification.txt`).

This is a statement about the arithmetic test. It is conditional on the same upstream
vertex-cut reduction as the q <= 2 pillar (see "Unverified / inherited" below).

## What is computed

Setup (as in the q <= 2 pillar): x0 = d + 4, w = d + 2, slope a = d + j for j = 0..4,
budget q + C(5-j, 2) units on slope j, p = w + x0 - e, and the charge of a component is the
sum over positive levels of the comparator T = [[0, U/sqrt p], [U^T/sqrt p, VP/p]],
VP = p(x0-a) I + w(E - x0 I) + H, each level rounded up on the 1/256 grid. Exactly,
the levels are the positive roots z of det(p z^2 I - z VP - W), W = U^T U, and
charge = rank(W) + pos(VP restricted to ker W) + sum_{n >= 1} neg(p n^2 I - 256 n VP - 256^2 W).
Inertia of integer symmetric matrices of order <= 4 is exact (sign variations of the
characteristic polynomial, which is real-rooted).

**Components.** The exterior facets split into ridge-connected components; the charge of a
configuration is the sum over components (inherited step). A component of size 1 or 2 is
the singleton or adjacent pair of the previous pillar. New here are connected components of
size 3 and 4.

**Geometry classification.** A ridge-connected component of q facets, each a (d+1)-set of
labels, is U minus T_a with |T_a| = t <= q - 1. Enumerating all label-pattern multisets with
|T_a| = t, distinct facets and connected ridge-adjacency gives, up to relabelling,
**1 geometry for q = 2, 3 for q = 3, 10 for q = 4** (every pattern has multiplicity one).
The census is recomputed by both programs.

**Selection data.** Each (facet, label) pair has a bit: whether the deleted facet is a link
facet. Bits on a ridge shared by several exterior facets are one variable. Labels lying in all
facets (the "core") enter only through the per-facet selected count m_a and, for each
ridge-adjacent pair, the overlap of the two selections; every other label is an explicit bit.
From the oriented boundary chains one gets, exactly,

* E_aa = d+1, E_ab = eps_ab on ridge-adjacent pairs; H_aa = h_a, H_ab = eps_ab * (shared ridge bit);
* W_aa = h_a (d+1-h_a);
* W_ab (adjacent) = eps_ab * sum_y (s_a(y) - b)(s_b(y) - b), a sum over the d shared labels;
* W_ab (share d-1 labels) = (s_a(a1) - s_a(a2)) (s_b(b1) - s_b(b2)) up to sign;

with a single sign eps_ab shared by E, H and the core part of W. The compact formulas are
checked against a direct chain-complex computation (boundary of the selected chain) on
random instances of every geometry (`compact vs explicit chain`), and the q = 1, 2 charges
are re-derived from explicit chains and compared with the closed forms of the previous
pillar (`engine vs closed forms`).

**E bound.** e is the smallest integer with E <= e I for the component (between d+2 and d+4: d+2 for a frustrated
triangle or the simplex-type quadruple, d+3 for most others, d+4 for the common-ridge quadruple and one more).
The sensitivity block repeats everything with e = d + q.

## Why the search is exhaustive

The charge is monotone non-decreasing in (H, W) in the Loewner order (more selected link
facets add PSD terms to H; W enters G_n with a minus sign). A box of core data therefore has a
valid upper bound obtained from H at its upper corner and a Loewner upper bound of W
(diagonal at its maximum on the box, off-diagonals at their centre plus a Gershgorin diagonal
slack). The program runs a depth-first branch and bound:

1. **Symmetry reduction on bits.** Bit assignments are reduced modulo the automorphisms of the
   geometry. On the simplex-type triple this leaves 4 classes (the 4 graphs on 3 vertices),
   on the simplex-type quadruple 11 (the 11 graphs on 4 vertices). Facets exchangeable by a
   symmetry of the whole configuration are sorted by m.
2. **Branch and bound on core data.** Per-facet counts are split first, then pair overlaps,
   with pairwise and triangle (inclusion-exclusion) tightening. A box is pruned when its
   bound is within budget on every slope; a single-point box that exceeds a budget is checked
   for realizability by an explicit class-count solve, and reported as a witness only if
   realizable.
3. **Independent cross-check of the search.** For small cases (q = 3 at d = 5, 6; q = 4 at d = 4)
   `verification.txt` contains brute-force enumeration of every bit assignment and every core
   selection pattern; the exact per-slope maxima agree with the branch and bound at both
   thresholds (max passes, max - 1 fails with a witness of exactly that charge).

Composite configurations use the exact singleton and pair maxima of the previous pillar:
q = 3: {2,1}, {1,1,1}; q = 4: {2,2}, {2,1,1}, {1,1,1,1}, and a connected triple with a singleton
(triple budget = q=4 budget minus the exact singleton maximum, slope by slope). These pass
through d = 13, so the boundaries above come from the connected components.

## Verification standards

* `verify.py`: float-free (AST gate), run with `python3 -I -B`.
* `verify.cpp`: C++17, `-O2 -Wall -Wextra -Werror -fsanitize=undefined -fno-sanitize-recover=all`.
* `verify_all.sh`: AST gate, UBSan build, Python vs C++ `cmp` into a temporary directory
  (never overwriting `verification.txt`), comparison to the stored receipt, and a `--mutate`
  negative control (wrong pair bound e = d+1 and a corrupted H entry) that exits non-zero in
  both programs with identical output.
* Control: the same code at k = 4 reproduces all 40 per-slope singleton/pair numbers of the
  k = 4 d = 5..9 vertex receipt.

## Unverified / inherited

* The vertex-cut Schur/Loewner reduction, the mean-extension step and the separation of
  U^T U across components come from the k = 4 write-up (and the q <= 2 pillar). Their proofs
  are not re-derived here; only the arithmetic downstream of them is certified.
* Components are assumed to contribute additively. Cross-component coupling through
  codimension-2 faces (pairs of facets sharing d-1 labels but no ridge, in different
  components) is not modelled; within a component it is.
* The facet-set classification takes each exterior facet to be a (d+1)-subset of labels, with
  adjacency meaning that two facets share d labels, and uses no further constraint from the
  surrounding complex. Every PASS therefore covers a superset of the configurations that can
  occur. A FAIL witness is an abstract exterior configuration; the test cannot exclude it, but it
  has not been shown to occur in an actual complex.
* Nothing here gives minimum degree, connectivity, a tail book cap, or an R_0. The test
  stops working beyond d = 12 (q = 3) and d = 10 (q = 4); a dimension-reduction lemma would be
  needed for larger d, as in the k = 4 chain.

## Reproduce

`./verify_all.sh` (about 7 minutes; the Python program dominates, the C++ twin takes about one
minute and runs in parallel). `./verify_all.sh --write` refreshes `verification.txt`.

SHA-256 of `verification.txt` (16,972 bytes):
`bed069a28fad689291ab229ab58f4747b8a6c159660b2f2f4e9ceb7cf8338a00`

Independent spot checks outside the verifier (separate chain-complex code, same exterior data):
q = 3, d = 13, three facets sharing one ridge, 9 core labels selected by all three, no ridge
selection, e = d+3: slope-4 charge 769 against budget 768; q = 4, d = 11, four facets sharing
one ridge, core selections of sizes 8, 7, 7, 7 (nested), e = d+4: slope-3 charge 1283 against
budget 1280.
