# Chen's Goldbach 1+2 under GRH for log N ≥ 200 via a deterministic-weight inequality (work in progress)

**Yi Yu**<br>
New York University<br>
Contact: [yy5652@nyu.edu](mailto:yy5652@nyu.edu)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24639669.svg)](https://doi.org/10.5281/zenodo.24639669)

> Assuming GRH for Dirichlet L-functions, we prove that every even integer N with log N ≥ 200 is the sum of a prime and an integer with at most two (distinct) prime factors, using two explicit inequalities built from deterministic sieve weights.

**Statement.** Assuming the Generalized Riemann Hypothesis for Dirichlet L-functions, every even N with log N ≥ 200 is p + m, with p prime and m either prime or a product of two distinct primes.

**How.** Two explicit inequalities built from deterministic sieve weights, each certified by outward-rounded interval arithmetic:
- 200 ≤ log N ≤ 468.438103: one closed interval (`reports/CODEX_P12.md`, `scripts/p12_*.py`).
- log N ≥ 468.438103: one inequality (`reports/CODEX_P8.md`, `scripts/p8_*.py`). One step uses the prime-label measure of §3.1 of the Our-Proof manuscript, credited there.

**Status (29 November 2026).** An external AI-assisted referee pass reproduced the two numerical endpoints with separate code and did not refute the theorem. It also found errors and gaps in the written proof, which are now being corrected:
- The global tangent inequality used in the half-line argument (`reports/CODEX_P8.md`) is false as stated; a local replacement argument that keeps the same constants is being checked.
- The mass-comparison hypothesis must use the actual coordinate W(x) log x / W(p).
- The adaptive certificate needs a written general slab-domination proof.
- Two quoted prime-counting estimates need narrower ranges: x ≥ 2657 for Schoenfeld's bound, and 3 ≤ r ≤ e^100 ≤ x for the bound specialised from Lee's table.

Treat the statement above as a result under revision until the corrected paper is posted here. The deterministic averaged weight and adaptive stopping both have precedents in the Our-Proof manuscript. The contribution here is the unaveraged recursion on integer moduli, its mass comparison and the two-inequality certificate.

**Why it matters.**
- The published peer-reviewed GRH threshold for explicit Chen is log N > e^14 (Bordignon–Starichkova, Ramanujan J. 64 (2024); e^15.85 in arXiv:2211.08844). This lowers it to log N ≥ 200.
- The public all-even GRH certificate (Our-Proof, Zenodo 24603388) covers 42.83 ≤ log N ≤ 4600 by 2,020 closed cells and treats log N ≥ 4600 separately. Above log N = 200 (294 of their cells, and their log N ≥ 4600 section) both are replaced here by two inequalities.
- With a separate certificate for 42.83 ≤ log N < 200, which this result does not verify, and the Goldbach verification below 4·10¹⁸ (Oliveira e Silva, Herzog, Pardi, Math. Comp. 2014), this gives Chen 1+2 for every even N ≥ 4 under GRH. Extending the inequality below 200 is in progress.

**Contents.**
- `reports/`: certified rounds and their referee reports. `CODEX_ROUND3.md` and `CODEX_ROUND4.md` give a 212-cell certificate for 42.83 ≤ log N ≤ 475 on the public sieve framework. `PRIORITY_ORIGINALITY_20261129.md` lists exactly which ingredients are ours, standard, or taken from the public manuscript.
- `scripts/`: certificate scripts (Python, python-flint arb).
- `lean/`: Lean 4 scaffolding of the statement and final assembly.

**Related work.** Chen (1973); Yamada (arXiv:1511.03409); Bordignon–Johnston–Starichkova (arXiv:2207.09452); Bordignon–Starichkova (arXiv:2211.08844); Our-Proof, github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture; Visio-Vanitas/buchstab-switching; subfish-zhou/goldbach-lean.

**AI use.** Claude (Anthropic) and OpenAI Codex were used to search the literature, draft and cross-check the arguments and write the certificate scripts; every numerical claim is certified by the scripts.

License: CC BY 4.0 for text, MIT for code.
