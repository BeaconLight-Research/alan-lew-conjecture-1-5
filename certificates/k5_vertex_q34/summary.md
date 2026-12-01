# Summary (rank k = 5, vertex omission, q = 3 and q = 4)

Exact vertex-cut inertia/occupation test, extended from q <= 2 to three and four exterior
facets, with a complete classification of connected exterior components (1 geometry for a
pair, 3 for triples, 10 for quadruples) and an exhaustive branch-and-bound over all selection
masks, reduced by isomorphism classes of contact bits (4 graphs on 3 vertices, 11 on 4).

* q = 3 is excluded for **6 <= d <= 12**; q = 4 is excluded for **6 <= d <= 10**.
* Hence every vertex of a minimal counterexample misses at least **4** facets for 6 <= d <= 12
  and at least **5** facets for 6 <= d <= 10 (combined with q <= 2, excluded through d = 13).
* Both ranges are sharp for the test: at d = 13 (q = 3) a triple reaches 769/256 > 768/256 on
  slope 4, and at d = 11 (q = 4) a quadruple reaches 1283/256 > 1280/256 on slope 3, each
  confirmed by an explicit chain-complex recomputation.
* Python (float-free, `python3 -I -B`) and C++17 (UBSan, `-Werror`) outputs are byte-identical;
  a brute-force cross-check, an explicit-chain cross-check, the k = 4 receipt control and a
  mutation control are included. Conditional on the upstream vertex-cut reduction and
  component additivity inherited from the k = 4 write-up.

SHA-256 of `verification.txt`: `bed069a28fad689291ab229ab58f4747b8a6c159660b2f2f4e9ceb7cf8338a00`.

Files: `verify.py`, `verify.cpp`, `verify_all.sh`, `verification.txt`, `REPORT.md`.
