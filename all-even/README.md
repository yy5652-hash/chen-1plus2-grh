# Chen's theorem for every even N ≥ 4 via a deterministic recursion on integer moduli

**Yi Yu**, New York University. For contact details, see the [main README](../README.md).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24649898.svg)](https://doi.org/10.5281/zenodo.24649898)

**Theorem.** Every even integer N ≥ 4 is p + m, where p is prime and m is either a prime or a product of two distinct primes. (This is Chen's 1+2. It is not Goldbach's 1+1.)

**What the theorem rests on.**
- For log N ≥ 42.83, the paper proves that GRH for Dirichlet L-functions implies the claim. This part does not depend on any proof of GRH.
- GRH itself comes from the Lean proof announced by Levent Alpöge, with Claude, on 20 November 2026 ([announcement](https://alpo.ge/remark.pdf); [lsernau/grh-lean](https://github.com/lsernau/grh-lean); [leanprover-community/riemann-hypothesis](https://github.com/leanprover-community/riemann-hypothesis)). Section 1.2 of the paper says exactly what is used and what we checked. We did not audit the whole GRH proof.
- For N < 4·10¹⁸, it uses the published verification of Goldbach's conjecture by Oliveira e Silva, Herzog and Pardi (Math. Comp. 83 (2014)).
- The numerical inequalities are certified by the scripts in `anc/`, with exact integers and outward-rounded ball arithmetic.

**Earlier work.** Li and Shen (the Our Proof Project) posted a proof of the same theorem before this paper, on 27 November 2026 ([Zenodo 24603388](https://doi.org/10.5281/zenodo.24603388)). It also has no GRH hypothesis and relies on the same GRH result. We make no claim of priority for the theorem. This paper gives a separate proof and a separately implemented certificate, developed after studying Li and Shen's work and using several of its ideas. Section 1 of the paper lists the credits, describes how we used their materials, and says what is ours compared with the cited works.

**Proof.** One deterministic Buchstab-type recursion on integer moduli is used on three ranges:

| Range of log N | Certificate |
|---|---|
| [42.83, 200] | 7 rows, each with one parameter set and one final sign test; 249 internal boxes; smallest margin 0.008138695163 |
| [200, 468.438103] | 1 row; margin 0.01837997 |
| [468.438103, ∞) | sign tests at 468.438103 and 640, then an analytic monotonicity argument |

These counts cannot be compared directly with the interval counts of other certificates.

**Files.** `main.pdf` (49 pages), `main.tex`, `CLAIMS.md` (what certifies each number; some rows refer to author-held records that are not included, as its first note explains) and `anc/` (scripts, recorded outputs and checksums). To run every certificate: `cd anc && sh run_all.sh` (Python 3.10 or later and python-flint 0.9.0; Numba is optional). A full run took about 93 seconds on an Apple silicon Mac with Numba.

**Review.** The text and certificates were checked by AI-assisted referees. An external ChatGPT review found one lemma with a missing coprimality condition and three smaller points. After these were corrected, its follow-up check found no remaining mathematical objection within its scope, which did not include the GRH proof. One sentence on related work was added after that check. The paper has not been peer reviewed by human referees.

**Lean.** No Lean formalisation of this paper's arguments is included.

**AI use.** Claude (Anthropic) and OpenAI's Codex and ChatGPT were used to search the literature, to draft, review and cross-check the arguments, and to write the certificate scripts and the text. The paper gives the full statement.

**Relation to our other paper.** [`../paper/`](../paper/) proves the case log N ≥ 200 under GRH ([doi:10.5281/zenodo.24639668](https://doi.org/10.5281/zenodo.24639668)). This paper revises and extends material from it and adds the range 42.83 ≤ log N ≤ 200.

License: CC BY 4.0 for text, MIT for code.
