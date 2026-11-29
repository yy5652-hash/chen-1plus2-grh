# Chen's Goldbach 1+2 under GRH for log N ≥ 200 via a deterministic-weight inequality

**Yi Yu**<br>
New York University<br>
Contact: [yy5652@nyu.edu](mailto:yy5652@nyu.edu)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24639668.svg)](https://doi.org/10.5281/zenodo.24639668)

> Assuming GRH for Dirichlet L-functions, we prove that every even integer N with log N ≥ 200 is the sum of a prime and an integer with at most two (distinct) prime factors, using two explicit inequalities built from deterministic sieve weights.

**Statement.** Assuming the Generalized Riemann Hypothesis for Dirichlet L-functions, every even N with log N ≥ 200 is p + m, with p prime and m either prime or a product of two distinct primes.

**How.** Two explicit inequalities built from deterministic sieve weights, each certified by outward-rounded interval arithmetic:
- 200 ≤ log N ≤ 468.438103: one closed interval (paper, Section 6 and Appendix A; `paper/anc/p12_*.py`).
- log N ≥ 468.438103: one inequality (paper, Section 5; `paper/anc/p8_*.py`). One step uses the prime-label measure of §3.1 of the Our-Proof manuscript, credited there.

**Paper.** [`paper/main.pdf`](paper/main.pdf) (20 pages). To run every certificate used in the paper: `cd paper/anc && sh run_all.sh` (needs Python 3.10 or later and python-flint 0.9.0).

**Corrections since v0.1 (29 November 2026).** The v0.1 reports contained a false global tangent bound, a mass-comparison hypothesis that was stronger than the one the certificate proves, no general proof for the adaptive certificate, and some quoted ranges that were too wide. An external AI-assisted referee found these problems and reproduced the main numerical values with separate code. The paper corrects all of them, with the theorem and all its constants unchanged (Lemmas 2.2, 2.5, 3.4, 5.1 and A.1, and Proposition 3.3). In a follow-up check, the referee asked for one more correction, to the choice of contour heights; it is in Appendix B. `reports/CODEX_P8.md` and `reports/CODEX_P12.md` are marked as superseded.

**Version 1.1 (29 November 2026).** The theorem, its constants and the paper PDF are the same as in v1.0. This version corrects the labels on the working reports: the false tangent bound was in `reports/CODEX_P8.md` and not in `reports/CODEX_P12.md`, and every report other than these two is now marked as not externally reviewed. The DOI badge above always leads to the latest version.

**What is new.** The unaveraged recursion on integer moduli, its mass comparison, the adaptive uniform certificate, and the two inequalities that cover log N ≥ 200. The deterministic averaged weight and adaptive stopping both have precedents in the Our-Proof manuscript. The paper gives the detailed credits.

**Why it matters.**
- The published peer-reviewed GRH threshold for explicit Chen is log N > e^14 (Bordignon–Starichkova, Ramanujan J. 64 (2024); e^15.85 in arXiv:2211.08844). This lowers it to log N ≥ 200.
- The public all-even GRH certificate (Our-Proof, Zenodo 24603388) covers 42.83 ≤ log N ≤ 4600 by 2,020 closed cells and treats log N ≥ 4600 separately. Above log N = 200 (294 of their cells, and their log N ≥ 4600 section) both are replaced here by two inequalities.
- With a separate certificate for 42.83 ≤ log N < 200, which this result does not verify, and the Goldbach verification below 4·10¹⁸ (Oliveira e Silva, Herzog, Pardi, Math. Comp. 2014), this gives Chen 1+2 for every even N ≥ 4 under GRH. Extending the inequality below 200 is in progress.

**Contents.**
- `paper/`: the paper, its source, certificate scripts and claim table.
- `reports/`: working reports and internal AI reviews, kept for the record. Where they differ from the paper, use the paper. `CODEX_ROUND3.md` and `CODEX_ROUND4.md` are drafts of a 212-cell certificate, without external review, for 42.83 ≤ log N ≤ 475 on the public sieve framework. `PRIORITY_ORIGINALITY_20261129.md` lists exactly which ingredients are ours, standard, or taken from the public manuscript.
- `scripts/`: certificate scripts (Python, python-flint arb).
- `lean/`: Lean 4 scaffolding of the statement and final assembly.

**Related work.** Chen (1973); Yamada (arXiv:1511.03409); Bordignon–Johnston–Starichkova (arXiv:2207.09452); Bordignon–Starichkova (arXiv:2211.08844); Our-Proof, github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture; Visio-Vanitas/buchstab-switching; subfish-zhou/goldbach-lean.

**AI use.** Claude (Anthropic) and OpenAI Codex were used to search the literature, draft and cross-check the arguments and write the certificate scripts; every numerical claim is certified by the scripts.

License: CC BY 4.0 for text, MIT for code.
