# Partial Eigenvalue Sums of Higher-Dimensional Up-Laplacians (Alan Lew's Conjecture 1.5)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24672171.svg)](https://doi.org/10.5281/zenodo.24672171)

Formalized reductions in **Lean 4.33.1** (`0 sorry`, `0 native_decide`, standard axioms only), deterministic exact-arithmetic certificates, and the preprint for:

> **Drew Garman**, *Sharp Partial Eigenvalue Sum Bounds for Higher-Dimensional Up-Laplacians: Complete Resolution for $r \in \{2,3,4,5\}$, Universal Low and High Ranks, and Sub-Half Linear Cutoffs* (2026).  
> Preprint PDF: [`paper/paper.pdf`](paper/paper.pdf) · LaTeX source: [`paper/paper.tex`](paper/paper.tex) · Zenodo Archive: [10.5281/zenodo.24672171](https://doi.org/10.5281/zenodo.24672171)

---

## Statement of Conjecture 1.5

> **Disambiguation Note:** This repository targets **Alan Lew's August 2025 Conjecture 1.5** (`arXiv:2508.04209`, the higher-dimensional Brouwer partial-sum conjecture for oriented up-Laplacians).  
> It does **not** target Alan Lew's earlier 2020 spectral-gap conjecture, which was resolved by Zhan, Huang, and Lin (*J. Combin. Theory Ser. A*, [`10.1016/j.jcta.2025.106091`](https://doi.org/10.1016/j.jcta.2025.106091)).

Let $X$ be a finite simplicial complex with $f_r(X)$ facets of dimension $r \ge 1$, and let $L_{r-1}^{+}(X) = \partial_r \partial_r^{\top}$ be its $(r-1)$-dimensional oriented up-Laplacian, with eigenvalues $\lambda_1 \ge \lambda_2 \ge \dots \ge 0$. Write $S_k(L_{r-1}^{+}(X)) = \sum_{i=1}^{k} \lambda_i$ for the $k$-th partial eigenvalue sum.

**Conjecture 1.5 (Alan Lew, `arXiv:2508.04209`).** For every finite simplicial complex $X$, every dimension $r \ge 2$, and every integer $k \ge 1$,
$$S_k\bigl(L_{r-1}^{+}(X)\bigr) \le f_r(X) + r k + \binom{k}{2}.$$

Let $K(r)$ denote the least integer $K \ge 1$ such that the inequality holds for all finite simplicial complexes $X$ and all ranks $k \ge K$.

---

## Summary of Main Results

1. **Complete resolution in four dimensions ($r \le 5$):**  
   Conjecture 1.5 holds unconditionally for every finite simplicial complex $X$ and every rank $k \ge 1$ in dimensions $r \in \{2, 3, 4, 5\}$, i.e., $K(2) = K(3) = K(4) = K(5) = 1$.
2. **Complete resolution of four universal ranks ($k \le 4$) and low codimension:**  
   For every dimension $r \ge 2$, the bound holds unconditionally for all ranks $k \in \{1, 2, 3, 4\}$, for all complexes of codimension $c = n - r - 1 \le 8$, and whenever $k \ge c - 2$.
3. **Uniform floor-free and sub-half asymptotic top walls:**  
   $K(r) \le 2(r+1)$ for all $r \ge 2$ (sharpened via exact verification to $K(r) \le \frac{12}{7}(r+1)$, with $K(6) \le 11$ and $K(7), K(8) \le 12$), and $\limsup_{r \to \infty} K(r)/(r+1) \le \frac{2009}{4075} \approx 0.4930 < \frac{1}{2}$ (sharpened to $\frac{3047601067}{6986940000} \approx 0.4362$, with $K(r) \le (r+1)/2$ for $r \ge 980{,}733$).
4. **Linear cone-free bottom wall and all-dimension high-rank closure:**  
   Conjecture 1.5 holds unconditionally in every dimension $r \ge 2$ for every rank $k \ge 2^{29}$ (sharpened via exact exterior-occupation verifiers to $k \ge 5{,}200$ and the sublinear codimension wall $k \ge \lceil 37\sqrt{c+1}\rceil$).

---

## Verification Coverage

This repository is a single-paper archive with **overall coverage: `Lean 4 + Exact Verifier + LaTeX PDF`**, split transparently across two verification layers:

| Component | Verification Coverage | Scope |
|---|---|---|
| [`lean/`](lean/) (43 modules + `Challenge/Basic.lean`) | `Lean 4 + Exact Verifier + LaTeX PDF` | Structural, spectral, and combinatorial reductions in Lean 4.33.1 (`0 sorry`, `0 admit`, `0 native_decide`, standard axioms only) |
| [`certificates/`](certificates/) (12 certificate directories) | `Exact Verifier (Python/C++) + LaTeX PDF (No Lean 4)` | Deterministic zero-float integer/rational computational bounds, replayable Python/C++17 verifiers, and audit reports (not formalized in Lean 4) |

---

## Lean 4.33.1 Formalization (`lean/`)

The directory [`lean/`](lean/) contains a **Lean 4.33.1** / Mathlib library formalizing the structural, spectral, and combinatorial reductions:

- **Modules:** 43 theorem modules + [`lean/Challenge/Basic.lean`](lean/Challenge/Basic.lean) summary & axiom audit
- **Strict build:** `lake build` with `warningAsError = true`
- **Completeness:** `0 sorry`, `0 admit`, `0 native_decide`, `0 custom axioms`
- **Axiom union:** `{propext, Classical.choice, Quot.sound}` only (verified in [`lean/VERIFICATION_LOG.txt`](lean/VERIFICATION_LOG.txt))

Key entry points:
- [`lean/Challenge/Basic.lean`](lean/Challenge/Basic.lean) — imports the headline modules and runs `#print axioms` on all main theorems.
- [`lean/LewMain.lean`](lean/LewMain.lean) — `LewDiagonal.diagonal_witness`, combining universal cutoffs, diagonal size ranges, ridge-diagonal, near-graph, and vertex-tail reductions.
- [`lean/LewVertexLink.lean`](lean/LewVertexLink.lean) — cone invariance (`cone_top_sum`, `cone_budget_iff`), vertex-link induction (`vertex_link_induction`), and subdiagonal tails.
- [`lean/LewUniversalCutoff.lean`](lean/LewUniversalCutoff.lean) & [`lean/LewWeightedCutoff.lean`](lean/LewWeightedCutoff.lean) — unweighted and weighted universal rank cutoffs.
- [`lean/LewCodimensionFour.lean`](lean/LewCodimensionFour.lean) & [`lean/LewRankCutoff.lean`](lean/LewRankCutoff.lean) — codimension-4 cutoff and rank-2 tail.
- [`lean/LewShifted.lean`](lean/LewShifted.lean) — shifted complex spectral and characteristic-polynomial reductions.

---

## Exact Computational Certificates (`certificates/`)

All computational bounds use deterministic, zero-float integer/rational arithmetic. Each certificate directory includes its report (`REPORT.md`), summary (`summary.md`), and verification logs or replayable Python/C++17 verifiers:

| Directory | Result Certified |
|---|---|
| [`certificates/uniform_2r1/`](certificates/uniform_2r1/) | Uniform floor-free bound $K(r) \le 2(r+1)$ and $k=3$ closure |
| [`certificates/uniform_12_7/`](certificates/uniform_12_7/) | Sharpened uniform bound $K(r) \le \frac{12}{7}(r+1)$ |
| [`certificates/r5_kge7/`](certificates/r5_kge7/) | Dimension $r = 5$ closure for ranks $k \ge 7$ |
| [`certificates/r5_k5_k6/`](certificates/r5_k5_k6/) | Dimension $r = 5$ closure for ranks $k \in \{5, 6\}$ |
| [`certificates/r5_k4/`](certificates/r5_k4/) | Dimension $r = 5$ closure for rank $k = 4$ (completing $r = 5$) |
| [`certificates/k4_d5_9/`](certificates/k4_d5_9/) | All-dimension $k = 4$ closure across $d \in [5, 9]$ |
| [`certificates/k4_final70/`](certificates/k4_final70/) | All-dimension $k = 4$ closure of the final 70 residual profiles |
| [`certificates/k4_d6_28profiles/`](certificates/k4_d6_28profiles/) | Dimension $d = 6$, rank $k = 4$ closure of the 28 residual profiles (`verify.py` / `verify.cpp`) |
| [`certificates/top_wall_0493/`](certificates/top_wall_0493/) | Asymptotic sub-half top wall $\limsup K(r)/(r+1) \le 2009/4075 \approx 0.4930$ |
| [`certificates/top_wall_0436/`](certificates/top_wall_0436/) | Sharpened asymptotic top wall $\le 3047601067/6986940000 \approx 0.4362$ (`verify.py` / `verify.cpp`) |
| [`certificates/floor_5200/`](certificates/floor_5200/) | All-dimension high-rank floor $k \ge 5{,}200$ (`verify.py` / `verify.cpp`) |
| [`certificates/k5_vertex_q34/`](certificates/k5_vertex_q34/) | Universal rank $k = 5$ vertex-omission exclusion: every vertex misses $\ge 5$ facets for $6 \le d \le 10$ and $\ge 4$ for $6 \le d \le 12$ (`verify.py` / `verify.cpp`) |

---

## One-Command Verification

```bash
./verify.sh
```

This runs:
1. A static audit confirming `0 sorry`, `0 admit`, `0 native_decide`, and `0` custom axioms across `lean/`.
2. `lake build` (`-DwarningAsError=true`) and `lake env lean Challenge/Basic.lean` (plus `lean4checker` if installed).
3. Exact zero-float Python verifiers in `certificates/` (requires Python 3.10+).

To build only the Lean library with precompiled Mathlib oleans:

```bash
cd lean
lake exe cache get
lake build
lake env lean Challenge/Basic.lean
```

---

## Repository Layout

```text
alan-lew-conjecture-1-5/
├── README.md
├── verify.sh
├── paper/
│   ├── paper.tex
│   └── paper.pdf
├── lean/
│   ├── lean-toolchain          # leanprover/lean4:v4.33.1
│   ├── lakefile.toml           # warningAsError = true
│   ├── lake-manifest.json
│   ├── VERIFICATION_LOG.txt    # Recorded lake build, #print axioms, and kernel check
│   ├── Challenge/Basic.lean    # Headline theorems & #print axioms audit
│   ├── LewMain.lean            # Main diagonal witness theorem
│   └── *.lean                  # 42 supporting modules
└── certificates/
    └── ...                     # 12 exact computational certificate directories (No Lean 4)
```

## Quick Facts & Verification

| Field | Value |
|---|---|
| **MSC2020** | `05E45` (Simplicial complexes), `05C50` (Graphs and linear algebra), `15A42` (Eigenvalue inequalities), `68V20` (Formalization of mathematics) |
| **Target Problem** | Alan Lew, Conjecture 1.5 (`arXiv:2508.04209`): $S_k(L_{r-1}^+(X)) \le f_r(X) + rk + \binom{k}{2}$ |
| **Established Results** | Unconditional closure for $r \in \{2,3,4,5\}$ ($K(r)=1$), universal ranks $k \in \{1,2,3,4\}$ ($\forall\,r \ge 2$), codimension $c \le 8$, uniform cutoff $K(r) \le \frac{12}{7}(r+1)$, asymptotic cutoff $\limsup K(r)/(r+1) \le \frac{3047601067}{6986940000} \approx 0.4362$, and all-dimension high-rank floor $k \ge 5{,}200$ |
| **Scope Boundary** | The general conjecture remains **open** for dimensions $r \ge 6$ and intermediate ranks $5 \le k < 5{,}200$ |
| **Formal & Exact Verification** | Lean 4.33.1 + Mathlib (`43` modules + `Challenge/Basic.lean`, `-DwarningAsError=true`, `0 sorry`, `0 native_decide`, axioms `{propext, Classical.choice, Quot.sound}`) + 12 zero-float Python/C++17 certificate suites |
| **One-Command Check** | `./verify.sh` |
| **Zenodo Archive** | [10.5281/zenodo.24672171](https://doi.org/10.5281/zenodo.24672171) |

---

## For Mathematicians & Referees — Independent Validation

Independent verification, formal-specification audits, and counterexample reports are welcomed.

- **Report issues or counterexamples:** Open a [GitHub Issue](https://github.com/BeaconLight-Research/alan-lew-conjecture-1-5/issues) or email **Drew Garman** at `dru@drewgarman.dev`.
- **2027 Lean 4 Preprints Hub:** [BeaconLight-Research/beaconlight-lean4-preprints-2027](https://github.com/BeaconLight-Research/beaconlight-lean4-preprints-2027)
- **Sibling Mathematical Repositories:**
  - [idirectships/solved-conjectures](https://github.com/idirectships/solved-conjectures) — Archival monorepo across 51 open-problem bundles
  - [BeaconLight-Research/spectral-graph-and-simplicial-theorems](https://github.com/BeaconLight-Research/spectral-graph-and-simplicial-theorems) — Spectral graph, simplicial (including the Lew §7.2 signless disproof), and Steklov theorems
  - [BeaconLight-Research/erdos-170-19-610-certified-proofs](https://github.com/BeaconLight-Research/erdos-170-19-610-certified-proofs) — Open Erdős problems (`#128`, `#170`, `#19`, `#610`)
  - [BeaconLight-Research/general-relativity-black-hole-theorems](https://github.com/BeaconLight-Research/general-relativity-black-hole-theorems) — 15 black-hole theorems in mathematical general relativity
  - [BeaconLight-Research/quantum-mub10-ame84-and-borsuk4](https://github.com/BeaconLight-Research/quantum-mub10-ame84-and-borsuk4) — Discrete geometry (Borsuk $d=4,5,6$), quantum information (`AME(8,4)`, $\mathbb{C}^{10}$ MUBs), and $\mathrm{CAT}(0)$ tensor rank

---

## License

MIT License (code and formalization); CC BY 4.0 (preprint).
