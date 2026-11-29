> **Note (version 1.2).** This is an earlier internal check. Parts of it are incomplete or out of date, including some references to the Our-Proof documents. For the credits, use the paper.

> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

# Priority and originality check, 2026-11-29 (all-even Chen 1+2 under Dirichlet GRH)

**Conclusion.** No one else has posted a GRH all-even 1+2 proof except Our-Proof. Their repo is unchanged since d5de7d8. "Independent certificate, 212 cells vs 2,020" is accurate as a count, but "independent route" is overstated. R3/R4 run on the public §4 framework, and P8 reuses the public §3.1 label measure. These must be credited (list in B4).

## A. Priority
1. arXiv: no explicit Chen paper for all even N in 2024–2026. The newest are BJS v6 (2025-06, unconditional N>exp(exp(32.7))) https://arxiv.org/abs/2207.09452 and BS (GRH) https://arxiv.org/abs/2211.08844 (journal version https://doi.org/10.1007/s11139-024-00866-x). The arXiv API (Chen's theorem / Goldbach / almost prime, newest first) shows only unrelated Nov 2026 papers. Hubbard https://hexagonmath.org/2610.00560v4 and https://doi.org/10.5281/zenodo.21453265 address large-N thresholds only (seen earlier, not re-read). Zenodo shows only the Our-Proof deposit https://zenodo.org/records/24603388 (one version, 2026-11-27), plus Goldbach-exception/GRH deposits that are not Chen.
2. Our-Proof repo https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture: HEAD is still d5de7d8 (2026-11-28 18:20Z, README only). No new commits, no change to method or cell count (2,020), no Lean for the middle range.
   - **Related project:** https://github.com/Visio-Vanitas/buchstab-switching (the Bilibili group). On main: 1+4 and 1+3 for all even N under GRH, with Lean. Branch feat/k2-pure-grh-v436 (commit 4d542b4, 2026-11-28 22:13Z) claims pure-GRH 1+2 only for N>=10^287. Its README says the gap [4e18, ~10^287) "remains open", so it is not all-even. Our half-line from log N=475 (about 10^206) starts below theirs. Unverified.
   - Lean Chen formalization for sufficiently large N: https://github.com/subfish-zhou/goldbach-lean (not all-even). Cite it in our Lean work and check its license before any reuse.
   - GitHub searches for "Chen theorem all even", "1+2 Goldbach Lean" and "chen_all_even" found nothing else.
3. Bilibili: BV1Qp1TzzE6f https://www.bilibili.com/video/BV1Qp1TzzE6f (NappuHidda, published 2026-11-28 17:36) covers 1+3. Its description says 1+2 "已由牛津大学学者完成" (already done by Oxford scholars). That refers to Our-Proof, whose co-lead Zihao Shen is listed as Oxford. A follow-up video is promised. Not found: any newer 1+2 announcement from this uploader (the API is blocked, and web search returns nothing), or any other "Oxford 1+2" report.

## B. Originality of our route vs the public manuscript (Global_1_2.pdf = G, analytic-bounds.tex = AB, pinned d5de7d8)
Legend: (i) ours, (ii) standard literature, (iii) taken from the public manuscript.
1. **R3, 102 cells on 42.83–120**
   - (iii) Pointwise Chen inequality with half-weight on medium primes, square subtraction, zy^3>e^b triple analysis, coefficients 1 and 1/2: AB §4.3 eq (3). The idea itself is Chen/Halberstam (ii).
   - (iii) Quadratic weight Λ(t)(t/N)(1−t/N) with X=N/6: AB §4.9.
   - (iii) Rosser support with tick cost, capacity k and the k>3j test; grouping a bin via e_r ≤ (Σg)^r/r!; the exp(−Σg/(1−g_max)) survival bound: AB §4.2.
   - (iii) Small-prime head block and signed grouping by primitive conductor: our C_u equals AB §4.7 eq (14) A_{v,u}. Removing head chains from the sequence: AB §4.1.1. Deletion inequality F(pu) ≥ F(u)/p: AB §4.10.1 (17).
   - (iii) Complementary ramps and plateau windows: AB §4.4, §4.15. Primitive projector, D/C factors, spacing H+B/m: AB §§4.10–4.12 (P10 records the same).
   - (i), mild: the common deletion (t,NH_0)=1 for all branches.
   - (i): one-sided Buchstab iteration with a branchwise nonnegativity cap. Prior art: AB §4.17 stopping prefixes, Brady, Iwaniec–van de Lune–te Riele.
   - (i): cube bound for all-large triples; unequal-cutoff kernel with Y_0=Y−.01. Setting Y_0=Y recovers the public kernel G (2.7)–(2.8).
   - (i): zero-sum majorant 0.254602 log f − 0.09378 + 7/12 (Round 1, own Hadamard derivation). The public uses the cyclotomic Dedekind zero sum, AB (15).
   - (ii): Lee–Nosal https://arxiv.org/abs/2312.05628 and Oliveira e Silva et al. https://sweet.ua.pt/tos/bib/4.12.html
2. **R4, 110 cells on 120–475**
   - (iii) Same ordinary skeleton as R3. The decreasing-tuple bound m_n=H^n/n! is AB §4.2's e_r bound. W_b(x)=x(1−x)(1−Σ_{j≤4}x^j/(bj)) is identical to AB §4.9 W_J with J=4. The ordered-pair coefficient 1/4 is AB §4.4. The equal-trapezoid kernel 2log(w/t_0−1)/w is the public G (2.7)–(2.8) kernel.
   - (i): depth-6 backward induction on bins.
   - (i): Selberg Λ² as the switched upper sieve, with |ρ_d|≤1, Σ[i,j]^{-1/2}≤2R, (1+½logR)^3, first moment with small-divisor cancellation. The public uses Rosser here; Selberg itself is (ii) (Halberstam, Kedlaya notes).
   - (i): tangent majorant of the concave kernel; the cell partition and parameters.
3. **P8, half-line from 475**
   - (i): deterministic raw-cap recursion with model-positive lower choice, 4-prime head certificate, smooth-modulus table, differenced weight w(v), boundary derivative of the triple convolution. Also qr-vs-s in the character sum (P6), where the public §3 uses q vs rs.
   - (iii) **Must credit:** the comparison coordinate X=W(x)log x/W(p) and step (2), X∫_X^{X'}du/u² = g_p. This is exactly the public G §3.1 (pp. 19–20) prime-label interval [J_x(p), J_x(p)/(1−g)] with density J/(gτ²), applied deterministically instead of averaged. P8 itself says "This is the left endpoint J_p of the prime-label interval in the public comparison."
   - (ii): F, f and the delay equations (Friedlander–Iwaniec), Chen half-weight (Halberstam), Lee–Nosal.
4. **Copying check**
   - Text: an 8-word shingle comparison of the five CODEX files against G+AB matched only URLs and the theorem statement. No copied prose.
   - Parameter tables and certificates: none copied. The import chains of codex3/4_certificate, p8_* and codex2_* open no public_src file or URL. Head supports are recomputed from the published rule, not imported.
   - Exception: Round 1's codex_cells.py fetched the public runs/*.log, but only its independent zero-sum kernel (codex_kernel.py) is in the final route.
   - Rules and formulas are reused openly: the AB §4.2 Rosser rule, AB (14), AB W_J, G (2.7).

### What must be credited or replaced
- (a) Credit the public AB §§4.2, 4.3, 4.4/4.15, 4.7, 4.9, 4.10–4.12 and G (2.7)–(2.8) as the framework of R3/R4, and G §3.1 for P8's comparison. Alternatively, replace (i) the Rosser rule with P8's deterministic recursion in R3/R4 and (ii) P8's step (2) with a direct mass proof.
- (b) Reword "independent route" to "an independent second proof and certificate on the public sieve framework". Name the new estimates: Selberg switched square, Buchstab truncation with nonnegativity cap, decreasing-tuple bins, cube bound, own zero-sum constant, deterministic raw-cap recursion, smooth-modulus count, triple-boundary derivative.
- (c) "212 cells vs 2,020" is numerically accurate (102+110 cells plus one half-line, vs 1+2,019 cells plus one half-line from 4600). The cells are not like-for-like. Ours use grouped bins and our cells stop at 475, theirs at 4600. Give the count with that caveat.
- (d) Add Visio-Vanitas (k2 branch) and subfish-zhou to related work.
