> **New paper (29 November 2026): [Chen's theorem for every even N ≥ 4](all-even/README.md).** [doi:10.5281/zenodo.24649898](https://doi.org/10.5281/zenodo.24649898). It proves that every even N ≥ 4 is p + m, with p prime and m either a prime or a product of two distinct primes. It proves that GRH implies this for log N ≥ 42.83, takes GRH from the announced Lean proof, and uses the published Goldbach verification below 4·10¹⁸. Li and Shen posted the same theorem earlier; the paper credits their work in detail. 
>
> **Lean proof (29 November 2026): [chen200-lean](https://github.com/yy5652-hash/chen200-lean)** ([doi:10.5281/zenodo.24650020](https://doi.org/10.5281/zenodo.24650020)). It proves the case log N ≥ 200 in Lean 4. The final theorem has no hypotheses and uses the published Lean proof of GRH; a separate theorem has GRH as its only hypothesis. Its README lists the checks, their limits, and the differences from the paper.
>
> **Related paper (29 November 2026): [A Bertrand postulate for Chen primes under GRH](https://github.com/yy5652-hash/chen-primes-grh)** ([doi:10.5281/zenodo.24653111](https://doi.org/10.5281/zenodo.24653111)). Under GRH, for every n ≥ 1 there is a Chen prime in (n, 2n]. It adapts the method of the all-even paper. For large n this is already known without GRH.
>
> The rest of this page describes our earlier paper, which proves the case log N ≥ 200 under GRH.

# Chen's Goldbach 1+2 under GRH for log N ≥ 200 via a deterministic-weight inequality

**Yi Yu**<br>
New York University<br>
Contact: [yy5652@nyu.edu](mailto:yy5652@nyu.edu)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24639668.svg)](https://doi.org/10.5281/zenodo.24639668)

> Assuming GRH for Dirichlet L-functions, we prove that every even integer N with log N ≥ 200 is the sum of a prime and a number that is either prime or a product of two distinct primes, using explicit inequalities on two ranges built from deterministic sieve weights. The proof was developed after studying Li and Shen's earlier work and uses several of its ideas.

**Statement.** Assuming the Generalized Riemann Hypothesis for Dirichlet L-functions, every even N with log N ≥ 200 is p + m, with p prime and m either prime or a product of two distinct primes.

**How.** Explicit inequalities on two ranges, built from deterministic sieve weights and certified by outward-rounded interval arithmetic:
- 200 ≤ log N ≤ 468.438103: one closed interval (paper, Section 6 and Appendix A; `paper/anc/p12_*.py`).
- log N ≥ 468.438103: sign tests at 468.438103 and 640, then a monotonicity argument (paper, Section 5; `paper/anc/p8_*.py`). Several steps in both ranges follow Li and Shen's work; the paper lists them in Section 1.

**Paper.** [`paper/main.pdf`](paper/main.pdf) (22 pages). To run every certificate used in the paper: `cd paper/anc && sh run_all.sh` (needs Python 3.10 or later and python-flint 0.9.0).

**Corrections since v0.1 (29 November 2026).** The v0.1 reports contained a false global tangent bound, a mass-comparison hypothesis that was stronger than the one the certificate proves, no general proof for the adaptive certificate, and some quoted ranges that were too wide. An external AI-assisted referee found these problems and reproduced the main numerical values with separate code. The paper corrects all of them, with the theorem and all its constants unchanged (Lemmas 2.2, 2.5, 3.4, 5.1 and A.1, and Proposition 3.3). In a follow-up check, the referee asked for one more correction, to the choice of contour heights; it is in Appendix B. `reports/CODEX_P8.md` and `reports/CODEX_P12.md` are marked as superseded.

**Version 1.1 (29 November 2026).** The theorem, its constants and the paper PDF are the same as in v1.0. This version corrects the labels on the working reports: the false tangent bound was in `reports/CODEX_P8.md` and not in `reports/CODEX_P12.md`, and every report other than these two is now marked as not externally reviewed. The DOI badge above always leads to the latest version.

**Version 1.2.** This version corrects the attribution and the description of related work. Li and Shen's earlier paper states its theorem for every even N ≥ 4 without a GRH hypothesis, and its proof uses an announced Lean proof of GRH; earlier versions of this paper called their result conditional. Earlier versions also said that the certificate uses none of their parameters. This was incorrect: the choice α = 1.93 follows their work, and some other values coincide. The paper now describes how we used their materials, corrects several references, adds missing credits, and cites their repository PDF and Zenodo record separately. The contributions are now stated only in comparison with the cited works. The theorem, the proofs, all constants and the certificate scripts are unchanged. The main theorem remains conditional on GRH.

**Version 1.3 (2026-11-29):** wording of the novelty statement only; mathematics, programs and certificates unchanged.

**Contributions compared with the cited works.** A combination of an unaveraged recursion on integer moduli with integer caps and nonnegative lower bounds; its comparison with the linear sieve by induction; the uniform certificate on [200, 468.438103]; and the combination with the half-line bound. Each idea in the recursion has precursors. The comparison intervals and many supporting steps come from Li and Shen's work, and the choice α = 1.93 follows it too. The paper gives the detailed credits and describes how we used their materials.

**Why it matters.**
- The published peer-reviewed GRH threshold for explicit Chen is log N > e^14 (Bordignon–Starichkova, Ramanujan J. 64 (2024); e^15.85 in arXiv:2211.08844). This paper proves the result for log N ≥ 200 under GRH. Li and Shen's earlier paper states the result for every even N ≥ 4, and its proof uses an announced Lean proof of GRH.
- Li and Shen's paper (Our-Proof; repository PDF at commit d5de7d8279fa276736c7413eae9557bd59670378) states its theorem for every even N ≥ 4 without a GRH hypothesis. Its proof uses an announced Lean proof of GRH. Their README describes the theorem as holding under Dirichlet GRH. The Zenodo record (24603388) is separate, and its PDF is not byte-identical to the repository PDF. They treat [42.83, 43] in Section 2, use 2,019 computer-checked cells on [43, 4600], and use an analytic half-line from 4600; their README counts the first two parts as 2,020 intervals. They report Lean formalizations of Sections 2 and 3, but not of Section 4. For log N ≥ 200 they use 294 cells and the analytic half-line. We give a separate proof for this range, with one final sign test on the closed interval and two on the half-line. These counts are not like for like.
- With a separate certificate for 42.83 ≤ log N < 200 (for example Li and Shen's, which this paper does not verify), and the Goldbach verification below 4·10¹⁸ (Oliveira e Silva, Herzog, Pardi, Math. Comp. 2014), this gives Chen 1+2 for every even N ≥ 4 under GRH. The new paper in `all-even/` covers 42.83 ≤ log N ≤ 200 with its own certificate.

**Contents.**
- `all-even/`: the paper for every even N ≥ 4, with its source, certificate scripts and claim table.
- `paper/`: the paper for log N ≥ 200 under GRH, with its source, certificate scripts and claim table.
- `reports/`: working reports and internal AI reviews, kept for the record. Where they differ from the paper, use the paper. `CODEX_ROUND3.md` and `CODEX_ROUND4.md` are drafts of a 212-cell certificate, without external review, for 42.83 ≤ log N ≤ 475 on the public sieve framework. `PRIORITY_ORIGINALITY_20261129.md` is an earlier internal check. Parts of it are incomplete or out of date, including some references to the Our-Proof documents. For the credits, use the paper.
- `scripts/`: certificate scripts (Python, python-flint arb).
- `lean/`: Lean 4 scaffolding of the statement and final assembly.

**Related work.** Chen (1973); Yamada (arXiv:1511.03409); Bordignon–Johnston–Starichkova (arXiv:2207.09452); Bordignon–Starichkova (arXiv:2211.08844); Our-Proof, github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture; Visio-Vanitas/buchstab-switching; subfish-zhou/goldbach-lean.

**AI use.** Claude (Anthropic) and OpenAI Codex were used to search the literature, draft and cross-check the arguments and write the certificate scripts; every numerical claim is certified by the scripts.

License: CC BY 4.0 for text, MIT for code.
