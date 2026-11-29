# Chen 1+2 for every even N ≥ 4 under Dirichlet GRH — independent route (work in progress)

Working repository of Yi Yu (New York University). Status: **private, in progress**.

Goal: a proof, independent of the existing public certificate (Our-Proof, github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture), that under the Generalized Riemann Hypothesis for Dirichlet L-functions every even N ≥ 4 is p + m with p prime and m prime or a product of two distinct primes; and a complete Lean 4 formalisation of the analytic part.

Current state (2026-11-29):
- N < 4·10^18: Goldbach verification of Oliveira e Silva, Herzog and Pardi (Math. Comp. 2014), cited.
- 42.83 ≤ log N ≤ 60: reports/CODEX_P9.md.
- 60 < log N < 200: in progress.
- 200 ≤ log N ≤ 468.44: one interval, own deterministic weights (reports/CODEX_P12.md).
- log N ≥ 468.44: own deterministic-weight inequality (reports/CODEX_P8.md); one step still credits the public §3.1 label measure.
- An earlier complete draft (reports/CODEX_ROUND3.md, CODEX_ROUND4.md, 212 cells) runs on the public sieve framework; see reports/PRIORITY_ORIGINALITY_20261129.md for exactly what is credited.
- lean/: Lean scaffolding (main statement, GRH hypothesis, final assembly).

Prior and related work: Chen (1973); Bordignon–Johnston–Starichkova (arXiv:2207.09452); Bordignon–Starichkova (arXiv:2211.08844); Our-Proof (Zenodo 24603388); Visio-Vanitas/buchstab-switching; subfish-zhou/goldbach-lean.

AI use: Claude (Anthropic) and OpenAI Codex were used to search the literature, draft and cross-check arguments, write certificate scripts and Lean code; all certified statements are checked by exact or outward-rounded interval arithmetic.
