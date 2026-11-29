# CLAIMS: every number in main.tex and what certifies it

**Files included.** The numerical certificate files and their recorded outputs are under `anc/`. References below to internal audit notes, Lean build or bridge records, and historical consistency-check logs describe author-held records that are not included in this archive. `anc/run_all.sh` does not check those records. Read each such row as an "author-reported record, not included".

Run `anc/run_all.sh` (python-flint 0.9.0; exits nonzero on any failure). Recorded outputs are in `anc/out/`.
`out/X.txt:n` is line n of the output of script X. "assert" is an assertion on exact integers, rationals or Arb balls in the named script; the run fails if it is false. "source" means the number is quoted from a cited work. "proof" means the number is derived in the text. A finite example is a "consistency check": it does not replace a proof.
Below, `rows` is `out/p11_uniform_certificate.py.txt`.

**What is not certified here:** the proofs of the cited theorems (including the GRH proof and the Goldbach verification), python-flint/Arb, Numba and the hardware.

## Abstract, introduction, Theorems 1.1-1.3

| Number | Certified by |
|---|---|
| 42.83 (= 4283/100), 200, join of all seven rows | `check_rows()` in p11_uniform_certificate.py; `rows:35` |
| 4·10^18; Goldbach for 4 <= N <= 4·10^18 (Theorem 1.3) | source: Oliveira e Silva, Herzog, Pardi 2014 |
| log(4·10^18) = 42.8328... > 42.83 | assert in `check_rows()`; `rows:2` |
| (2/3)·mu_i·N·Vbar_N(z)/L, z = N^{a_i}, product over odd primes p <= z with p not dividing N | proof of Prop. 7.9; mu_i from Table 4 |
| margin 0.01837997; 0.01225 | `out/p12_certificate.py.txt:6-7`, assert `margin > .01837997`; (2/3)·0.01837997 = 0.0122533 |
| 468.438103 | `out/p12_certificate.py.txt:7`; `out/p8_certificate.py.txt:9` |
| K(L) = K_4 below 640 and K_6 from 640, positive; K(4600) > 0.0532 | `out/p8_certificate.py.txt:7,9,10` and the proof of Prop. 5.2 |
| [42.83,43]; [43,4600]; 4600; 2,019 | source: Li-Shen, repository PDF `Global_1_2.pdf` at commit d5de7d8279fa276736c7413eae9557bd59670378, pp. 2-3 and 25-26 (read for draft 2) |
| 2,020 | source: their README, as reported in AUDIT_attribution.md (README not opened for draft 2) |
| 1,725; 294; none straddles 200; counts agree with the run logs | source: AUDIT_attribution.md, section 5 (text count of `section-4/commands.txt` and the 104 run logs at the same commit). Not recounted for draft 2. No code from their repository was run, according to our records |
| Lean reports on Li-Shen's Sections 2 and 3; separate entry point without a GRH hypothesis | source: their PDF p. 3 (read) and README (from AUDIT_attribution.md and CHANGES_v12.md). Their Lean code was not checked |
| alpha = 1.93; 42.83; degree 4 in W_L; q >= 59; exponent 25; b = 1/3; falling ramps of length 1 also occur in Li-Shen | source, read for draft 2: PDF p. 5 (1.93), p. 3 (42.83), pp. 9 and 15 (degree 4), p. 7 (59), p. 18 (1/3), p. 9 (ramps); analytic-bounds.tex, Section 1.12.1 (25) |
| a = 0.094 (Section 6), a = 0.096 and b = 0.349 (Section 7) also occur in their command list | source: CHANGES_v12.md (`--z .094` in 59 of 104 lines) and AUDIT_attribution.md. Command list not opened for draft 2. Our records do not show where 0.094 or the Section 7 search grid came from |
| Zenodo PDF not byte-identical to the repository PDF | source: AUDIT_attribution.md (MD5 2cca8724... from the Zenodo API). Repository PDF MD5 0a25353f6fa0db5177953095720ac224, recomputed for draft 2. The Zenodo file was not downloaded |
| commits 9fdb2b25..., 95c0bcbd... (28 November 2026), 9d4c3a40... (28 October 2026) and the sentences on the two related repositories | source: AUDIT_attribution.md, section 7, quoted as given. Repositories not opened for draft 2 |
| commit 1e1f2a95... (28 November 2026), cutoff 3^119081 and the sentence on Patric-Lee/explicit-chens-theorem | source: the README on the main branch on 29 November 2026, when 1e1f2a95 was its latest commit. Its code and proof were not opened |
| page and equation references to Li-Shen | checked against the PDF text of all 28 pages and against analytic-bounds.tex. Printed page numbers of analytic-bounds.pdf are from AUDIT_attribution.md |
| boxes 22, 28, 42, 53, 25, 35, 44; 249 = 149 + 100 | `rows:9,13,17,21,25,29,33` (`boxes=ordinary+switched`) and addition |
| 37 head entries per sweep on [200, 468.438103] | `out/check_revision.py.txt:17-18` |
| exp exp 36; exp exp 32.7; exp exp 15.85; e^14 = about 1.2·10^6; 13.375 | source: Yamada; Bordignon-Johnston-Starichkova; Bordignon-Starichkova (arXiv and journal); Hubbard's page. Checked for paper_grh200 |
| 20 November 2026 (GRH announcement); "with Claude" | source, read 2026-11-29: PDF metadata and text of remark.pdf ("working with Claude"; "Claude and I have also formalized the arguments"); READMEs of lsernau/grh-lean at 72fead10... and of the community repository at 9ddcda64... |
| 10 August 2026; Alpöge is one of Anthropic's mathematicians | source, page source read 2026-11-29: anthropic.com/research/riemann-zeta ("Levent Alpöge and Ralph Furman, two of Anthropic's own mathematicians"). That page is about an earlier result and predates the GRH announcement |
| No Lean formalisation of the paper's arguments is in the ancillary files | true of this package; the paper makes no Lean claim about its own theorems |
| commits 72fead10... (directory grh/, Lean 4.35.0) and 9ddcda64... (Lean 4.37.0-rc1); targets Lib, New and Main; axioms propext, Classical.choice, Quot.sound | lean_proofs/grh_port/results/{pins.txt, compact435.log, community437.log, bridge_output.txt}. All five files in its SHA256SUMS match. The label `compact435/grh` in these files means the directory `grh/`, not `grh-compact/`. The sentence on the Mathlib cache is from build2.sh (`lake exe mathlib/cache get`), which is not in SHA256SUMS. The full build logs were not saved |
| the GRH theorem implies our Lean statement of GRH | lean_proofs/grh_port/GRHBridge.lean and results/bridge_output.txt (exit 0 in both builds) |
| community `main` is based on a copy of `grh/` at 72fead10... | source: README at commit 9ddcda64..., read 2026-11-29 (again for draft 2) |
| 27 November 2026, Zenodo 24603388, DOI | source: Zenodo record page, read 2026-11-29 |

## Section 2

| Number | Certified by |
|---|---|
| 24.4; 43.1; e(t) | source: Lee-Nosal v4, Cor. 1.3 and (4). Ranges used in Sections 5-6: `out/check_revision.py.txt:9`. In Section 7, Lee-Nosal is used at arguments x >= 10^6 (asserts in `theta_signed` and `scaled_excess`) or t >= 16; the coordinate check uses x >= 10^6 |
| 2657; 0.163588...; 0.075712...; 143 | source: Schoenfeld Cor. 1; `out/check_revision.py.txt:8-9` |
| q_G <= 0.640; 4·10^18; 10^9; 1.1 | source: BS Lemmas 3 and 5; assert `q_grh(Y) < 0.64` in p8_certificate.py |
| 1.44270; 2.67049; 2.16984e-18; 0.2401837 < 0.25 | source: Lee, arXiv v2; `out/check_revision.py.txt:10` |
| 0 <= x - theta(x) <= 1.95 sqrt(x), used for 10^6 <= x <= 10^19 | source: Büthe, Thm. 2, (1.6)-(1.7) (arXiv:1511.02032, text read 2026-11-29); range 1427 <= x from Lichtman-Pomerance Prop. 2.1. Lower limit of use: asserts `t>R(10**6).log()` in p11_uniform_primes.py |
| Lemma 2.8(a): sqrt(3), 8; 25 | assert in p8_certificate.py; proof in App. B with constants in `out/check_revision.py.txt:12` |
| Lemma 2.8(b): 0.26, 0.5; alpha = 1.93 | proof; asserts in `contours()` of p12_checks.py |
| Lemma 2.8(c): 0.254602, -0.09378, 7/12 | asserts in codex_kernel.py; `rows:3-5`. 7/12 is proved exactly in App. B |
| Lemma 2.8(d): 59, -0.29718 | asserts in `check_inputs()` of p11_uniform_checks.py; monotonicity in q proved in App. B |

## Sections 3 and 4

| Number | Certified by |
|---|---|
| cap-13 example; k = 0.99978; beta = 1.542; epsilon = 9·10^-8; 16 subsets; 65 checks; 2.6357; 4 | p8_weights.py (`check_head`); `out/p8_weights.py.txt:1` |
| 5,761,454 primes; 0.99978001; 0.9997800193...; 0.99977 | `out/p8_weights.py.txt:2-3`; `out/check_revision.py.txt:11` |
| 384 cases (Remark 3.7) | `raw_tails()`; `rows:6` (consistency check) |
| 15015 = 3·5·7·11·13 | arithmetic |
| 0.74130; 0.9982; 10^6; C_* > 0.74130753; ratio > 0.99834146 | `coordinate()` in p12_checks.py; `rows:6`; `out/p12_certificate.py.txt:2` |
| raw-cap gaps and multipliers | `cap_options()` in p12_weights.py (exact rationals, all 32 subsets) |

## Section 5 (unchanged certified numbers; the four p8 scripts and their six outputs are byte-identical to paper_grh200)

| Number | Certified by |
|---|---|
| a, b, t_i, ell; a + 3b > 1 | parameters in p8_certificate.py; a + 3b = 1.013747 |
| 6·(1/4)·(2/3) = 1 and 2·(1/4) = 1/2 | proof |
| O > 3.0115623596; 10^-44; d1 < 0.000121077; d2 < 0.03670131; M < 1.5247971973; S < -2.61283 | `out/p8_certificate.py.txt:1`; `out/p8_crosscheck.py.txt:1`; asserts |
| (12): 512; 467a; the five pairs (h = 0, 2, 4, 6, 10); 0.37; 3072 = 6*512; e^-6; proof of Psi(X) <= D_j X | proof in Section 5.3; p8_density.py (`density_table`, with `retreat` = ceil(3072/T_0)) |
| (13): 0.37; 44; 0.001; 0.26; 0.108 | proof; Lee-Nosal (4) (range x >= 43.1, Lemma 2.1); asserts in `check_prime_tail()` |
| tau_i, Dbar, d_1, d_2 (512 parts) | proof in Section 5.3; `exponent()`, `density_at()` and the loop over `pieces` in `fixed()` of p8_certificate.py |
| (4L+10)e^{-L/2}; 3/2 | proof in Section 5.3; `ap_coefficient()` in p8_certificate.py |
| 1.28; 2 (class bound, j = 6) | proof; assert `2+R("1.28")*...` in `fixed()` |
| 0.501 (centering, remark only) | proof: 2*0.55*0.5/log 3 = 0.50064. The script uses 4 |
| 0.70653; -0.0499487...; C_2 = 1/(ab^2) | `out/check_revision.py.txt:1,4`; proof of Lemma 5.1 |
| [1.51905002, 1.51910045]; 1.51922000 | `out/p8_crosscheck.py.txt:2-3` (consistency check at L = 469) |
| formulas (17) of sigma and nu; sigma < 3.31079495600; nu < 1.08500940162 | proof in Section 5.5; `r_short`, `weighted_q`, `sigma` and `nu` in `fixed()`; `out/p8_certificate.py.txt:2` |
| 4/3; 1/4; 2.64; 1.10; 0.55; 1.32; 2.001; 640; e^100 | asserts and constants in `fixed()` and `budget()` of p8_certificate.py; `out/check_revision.py.txt:10` |
| degrees; 43.008832; 71; 23; 467(1/2 - t_i/k) > 5; slope > 0 | proof of Prop. 5.2; `out/check_revision.py.txt:15`; asserts in `fixed()` |
| all entries of Table 3; 8.49e-10; -5.97e-10; 0.0574981 | `out/check_revision.py.txt:16`; `out/p8_certificate.py.txt:4-10` |
| 475, 0.0014486; 735, 1.1256e-5 (0.500001 and 10^6: `plain` branch of `fixed()`, proof in Remark 5.3) | `out/p8_certificate.py___one_piece.txt:2`; `out/p8_certificate.py___plain.txt:2` |
| 0.0266267; 0.0059; 0.0420627 | `out/check_revision.py.txt:16`; source: Li-Shen Prop. 3.1 and p. 24, as checked for paper_grh200 |

## Section 6 (unchanged certified numbers; in p12_certificate.py only the printed process priority was removed)

| Number | Certified by |
|---|---|
| 47/500; 1/3; 17/100; 43; 1.086; ramps 1/5 and 1; 8000; 4000; 1024; 2^-38 | p12_certificate.py, p12_weights.py, p12_triples.py |
| 3/2; 13; 2L^2; 3/4 and 1/4 (log conductors); 0.01; 0.26; 0.51 | proof; asserts in `contours()` of p12_checks.py (with the larger 1.75 in place of 3/2); `ordinary_price` in p12_certificate.py |
| fees 6e^{-(1/2-xi)L}(0.26(xi L+log v)+0.51) and 143(xi L+log v+22)^3 e^{-(1/2-xi)L} per head character | proof in Section 6.3; `fee_vectors()` in p12_weights.py applies the factor e^{xi L} once; `ordinary_price`, `spectral_price` |
| 0.00110777354 and its formula | `elementary` in p12_certificate.py; `out/p12_certificate.py.txt:6` |
| 2,472 and 3,079 slabs | `out/p12_certificate.py.txt:3` |
| 278637908·2^-38; 0.781238571; 120391711377·2^-38 | `out/p12_certificate.py.txt:4` |
| 1.084746175; 0.000490245; 8,192 | `out/p12_certificate.py.txt:5`; `check_mass()` |
| 0.98; 0.37; 19; 0.055; 22; 143 | proof in App. C; asserts in `check_spectrum()` |
| 2.31603082783; 2.29654307444; 0.01837997 | `out/p12_certificate.py.txt:6` |

## Section 7 and Table 4

Table 4 holds upper bounds O and S and the lower bound mu = 1 - O - S. The driver asserts mu >= target > 0 in every row. Each target is mu rounded down to a multiple of 10^-9. No margin from the parameter search was copied.

| Row | O, S, mu, boxes | Target (units 10^-12) |
|---|---|---:|
| [42.83, 45] | `rows:7-9`: 0.837049172196, 0.154812132641, 0.008138695163, 13+9 | 8138695000 |
| [45, 48] | `rows:11-13`: 0.832144305994, 0.156728529101, 0.011127164905, 17+11 | 11127164000 |
| [48, 53] | `rows:15-17`: 0.835369924067, 0.147815385506, 0.016814690427, 25+17 | 16814690000 |
| [53, 60] | `rows:19-21`: 0.806871375806, 0.169087654760, 0.024040969434, 32+21 | 24040969000 |
| [60, 80] | `rows:23-25`: 0.818525141946, 0.166268012763, 0.015206845291, 15+10 | 15206845000 |
| [80, 120] | `rows:27-29`: 0.822811233477, 0.159004028519, 0.018184738004, 21+14 | 18184738000 |
| [120, 200] | `rows:31-33`: 0.814349172965, 0.166183686395, 0.019467140640, 26+18 | 19467140000 |

| Number | Certified by |
|---|---|
| a, b, ramp, d, (G, J, ratio) for each row | `ROWS`, `LOW`, `HIGH` in p11_uniform_certificate.py |
| conditions (18); 0.23; 59; 3.6; log 10^6 | asserts in `certify()` and `ordinary_cost()` (p11_uniform_profile.py), `principal_band()` (p11_uniform_triples.py) and `scaled_excess()` (p11_uniform_primes.py) |
| integer G and J; exact inputs; b > 1/3 | `exact()` and asserts in `certify()` |
| 1.95; 10^19; 16; 1/256; 2^-64; Omega(t) = 1/(1-e(t)) for t >= 16; 1/(1-e(16)) as the tail of the finite table | Lemma 7.1; `envelopes()`, `theta_signed()`, `discrepancy()`, `coordinate_ratio()` |
| e^4.32 (smallest z) | arithmetic: 0.096·45 = 4.32; the other rows are larger |
| 80 primes up to 419; 10(L+200)^2; 200; 225; 7/2 | proof of Lemma 7.2; assert on log conductors in `check_inputs()`; `HEAD` and `OrdinaryPrice` in p11_uniform_sieve.py |
| at most 30 head primes; exact prefix <= 20; degree <= 5 | `anchored()`, `base_table()` and `head_options()` in p11_uniform_sieve.py |
| 1/18, 1/4, 10/3, 5/6 (Lemma 7.3); 9/2 | proof |
| 24 threshold endpoints; 24 square bins; formulas of Prop. 7.4 | proof; `medium_samples()` and `ordinary_cost()` in p11_uniform_profile.py |
| 1/50; 25/12; 3 and 6 in the small-prime charge | proof; `SwitchPrice` and `tiny` in the code |
| 4/27; 8/9; 12; 144; 64; 2.6; exponents 2 to 7 | proof of Section 7.7; `principal_band()` |
| 512 parts for the moments m_k | `moments()` |
| seven alpha; 512 terms; powers 3 to 24 and from 25; log 25 | proof of Lemma 7.6; `poisson()` |
| 1/2 and 2 in Lemma 7.7 | proof; `norm_coeff()` |
| degrees 3 and 2; exponents k | proof of (31); `SwitchPrice.prepare()` |
| inequality (32) | assert `sw*debit*(...).exp()<R(1)/2` in `certify()` |

## Section 8 and appendices

| Number | Certified by |
|---|---|
| 144-288 bits, and 400 bits for one mesh comparison | `ctx.prec`: p8_weights 144, p8_density/p12/p11 160, p8_certificate 176, codex_kernel 288; 2*160+80 = 400 in `trace_slabs()` of check_revision.py |
| run times | measured on 2026-11-29 on this machine: complete run 93 s with Numba (draft 1 and draft 2). The seven rows took 72 s with Numba and 95 s without it, so the complete run without it takes about two minutes |
| python-only run gives the same columns | `logs/rows_python_fallback.log`: all seven ROW lines are identical |
| 2^-33; 2^60; 2^30 | `S`, `transport()` and `anchored()` in p11_uniform_sieve.py |
| App. A (Section 6): 2^-38, 4001, 24, 37 | `out/check_revision.py.txt:17-18` |
| App. B: 2.13; 0.815; 7.7; 20; 23.86; 25 | proof; `out/check_revision.py.txt:12` |
| App. C: J = 12/A + 5/A^2; 4; 1/(1.5e); 6; 12; 19; 19/15 | proof; `out/check_revision.py.txt:13-14` (consistency check for J); `check_spectrum()` |

SHA-256 of all files in anc/, including the recorded outputs: `anc/SHA256SUMS`.

## Consistency checks for draft 2 (NOT part of the certificate)

`logs/checks_draft2/` holds floating-point and comparison checks with their logs. No number in main.tex depends on them.
- `check_table_sigma_nu.py`: a separate implementation, from the text, of the table, d_1, d_2, sigma and nu. It agrees with the recorded output. It also compares the table with exact counts for small z, (13) with the primes up to 4*10^6, and the column bounds with sums over primes for L from 33 to 36. These parameters are outside the proved range, so the runs test the formulas only.
- `check_omega_fees.py`: compares Omega and the Section 6 fees in anc/ with the text.
- `diff_draft1_draft2.txt`: environments, displays and decimals that differ between the two drafts.
