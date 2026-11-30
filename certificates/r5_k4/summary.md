**[WHOLE r=5 k=4 RANK CLOSED]** For every finite family of \(m\) 5-simplices, \(S_4\le m+26\). The bound is sharp. A family of 10 facets attains \(S_4=36\).

**[WHOLE r=5 CONJECTURE SOLVED]** Together with the supplied theorems at ranks 1–3 and 5 onward, this establishes **\(K(5)=1\)**. [Full proof and theorem dependencies](./REPORT.md)

At order 17, r5_k5_k6’s sharpened comparison cleared all 120 spectral vertex pairs by a margin of \(1767/4096\). Two further bounds closed the remaining branches. The unrestricted scan covered all **5,256 count cells**, including both unbounded ranges.

The exact Python and UBSan C++17 verifiers **exited 0** and produced byte-identical transcripts. The driver performed its comparisons in `$TMPDIR` and preserved `verification.txt`. [Replay script](./verify_all.sh) · [Verification receipt](./verification.txt)