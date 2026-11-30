**[WHOLE d=6 k=4 CLOSED]** All 28 k4_final70 profiles are excluded. The tail pair `(5,2)` has 11 exclusions and `(6,3)` has 17. **Zero profiles remain.**

Under the inherited reductions, dimension six cannot be the least dimension of a counterexample. The all-dimension rank-four bound now depends only on dimension five. [Proof report](./REPORT.md)

The exact Python and UBSan C++17 verifiers both exited 0. Their 1,007-byte outputs matched each other and the recorded transcript byte for byte. The replay performed both comparisons under `$TMPDIR` and preserved `verification.txt`. [Replay script](./replay.sh) · [Recorded transcript](./verification.txt)