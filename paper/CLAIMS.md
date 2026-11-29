# CLAIMS: every number in main.tex and the line that certifies it

Run `anc/run_all.sh` (python-flint 0.9.0; exits nonzero on any failed assertion). Outputs land in `anc/out/`.
`out/X.txt:n` means line n of the output of script X. "assert" means the inequality is an `assert` on Arb balls or exact rationals in the named script (no printed line; the run fails if it is false). "source" means the number is quoted from a cited work, not computed.

The general lemmas are proved in main.tex. A finite example (an exact CRT example, a sample point, one value of L) is listed as a "consistency check"; it supports a proof but does not replace one.

## Abstract, Theorem 1.1, Corollary 1.2

| Number in paper | Where | Certified by |
|---|---|---|
| 200 (left end of the closed interval) | Thm 1.1, Prop 6.2 | `out/p12_certificate.py.txt:7` (`CERTIFIED ... [200, 468.438103]`) |
| 468.438103 (P12 right end, P8 left end) | Thm 1.1, Props 5.2, 6.2 | `out/p12_certificate.py.txt:7`; `out/p8_certificate.py.txt:9` |
| margin > 0.01837997 | Prop 6.2, (N3) | `out/p12_certificate.py.txt:6` (margin 0.01837997987155553 ± 1.6e-18); `assert margin > .01837997` in p12_certificate.py |
| 0.01225 U_N N/L^2 | Thm 1.1(1), Prop 6.2 | (2/3)(0.01837997) = 0.0122533 > 0.01225, from the margin line above |
| K(L) = K_4(L) for 468.438103 ≤ L < 640 and K_6(L) for L ≥ 640; positive throughout | Thm 1.1(2), Prop 5.2 | `out/p8_certificate.py.txt:9` (K_4 at the left end), `:10` (K_6 at 640), and the monotonicity proof of Prop 5.2 |
| K(4600) = K_6(4600) > 0.0532 | Thm 1.1(2) | `out/p8_certificate.py.txt:7` (0.0532534595179) |
| e^14, e^15.85 | Intro, abstract | source: BS journal abstract (Ramanujan J. 64 (2024) 1213–1242; abstract text via Semantic Scholar record of DOI 10.1007/s11139-024-00866-x) and arXiv:2211.08844 abstract |
| exponent 13.375 and its dependencies (Thms 5, 6, 7 and Lemma 9 of BS; fixed-level linear sieve) | Intro | source: abstract and author comments on the page hexagonmath.org/2610.00560v4 (the note itself was not opened) |
| exp(exp(32.7)) | Intro | source: arXiv:2207.09452v6 abstract |
| exp exp 36 | Intro | source: arXiv:1511.03409 abstract |
| 4·10^18, log(4·10^18) = 42.8328… | Cor 1.2 | source: Oliveira e Silva–Herzog–Pardi 2014; arithmetic |
| 2,019 cells, 1,295 on [43,106], 724 on [106,4600]; 2,020 intervals | Intro | source: Li–Shen, repository PDF `Global_1_2.pdf`, p. 2 (2,019) and the Section 4 table on p. 26 (1,295 and 724); the number 2,020 is from their README, which counts Section 2 as one more interval. A recount from `section-4/commands.txt` (104 `--cover` lines) and the `PASS ... on N closed cells` lines of `section-4/runs/*.log`, read as text, gives 2,019. All files are at commit d5de7d8279fa276736c7413eae9557bd59670378. No code from their repository was run, according to our records |
| 294 cells in [200,4600]; none straddle 200; 1,725 cells in [43,200] | Intro, Cor 1.2 | own count from the same two text files (both give 294); 2,019 − 294 = 1,725 |
| α = 1.93, a = 0.094, b = 1/3 and falling ramps of length 1 also occur in Li–Shen's work | Intro | source, repository PDF and command list at the same commit: α = 1.93 on p. 5 (our choice follows it), b = 1/3 in Section 3.1 (p. 18), ramps of length 1 on p. 9; `--z .094` in 59 of the 104 lines of `section-4/commands.txt` (text count) |
| Zenodo record 24603388, 27 November 2026; its PDF is not byte-identical to the repository PDF | Intro, references | source: audit of the Zenodo API record (MD5 2cca8724d7f55e17f879b41cdde3617b); repository PDF MD5 0a25353f6fa0db5177953095720ac224, recomputed locally. The Zenodo file was not downloaded |
| 0.0059 and 0.0420627 (units U_N N/L^2) | Remark 5.3 | source: Li–Shen Prop. 3.1 (p. 17) and the last display of its proof (p. 24), with Θ = U_N N/L^2 as defined there |
| 0.0266267 U_N N/L^2 = K_6(4600)/2, smaller than 0.0420627 | Remark 5.3 | `out/check_revision.py.txt:16` |

## Section 2 (inputs)

| Number | Certified by |
|---|---|
| 24.4, e(t) = 3t e^{-t/2}/(8π); 43.1 for the weighted sum | source: Lee–Nosal v4 Cor. 1.3 (4)–(7); all arguments used are in range: `out/check_revision.py.txt:9` |
| 2657 (Lemma 2.2); failure at x = 3 (0.163588… > 0.075712…); log x > 143 in every use | source: Schoenfeld Cor. 1. The range was checked in later papers that cite the corollary; the label (6.18) was not checked in the original; numbers: `out/check_revision.py.txt:8-9` |
| q_G ≤ 0.640; 4·10^18; 10^9; 1.1 | source: BS Lemmas 3 and 5; `assert q_grh(Y) < 0.64` in p8_certificate.py |
| 3 ≤ r ≤ e^100 ≤ x; 1.44270, 2.67049, 2.16984e-18; 0.2401837 < 0.25 | source: Lee (arXiv v2) Thm 4.3, Cor. 4.4, Table 5; `out/check_revision.py.txt:10`; also asserted in p8_certificate.py |
| √3/2, 8 (Lemma 2.7(a)) | assert `(euler_series + 1/s + 1/(s-1))/alpha < 8` in p8_certificate.py |
| 1.93, 0.26, 0.5 (Lemma 2.7(b)) | asserts in `contours()` of p12_checks.py |
| 25 (Lemma 2.7(a)) and 40 (Lemma 2.7(b), not sharp: 25/2 would do) | proof in Appendix B; its constants 2.13, 0.815, 7.7, 20, 23.86: `out/check_revision.py.txt:12` |

## Section 3 (weights)

| Number | Certified by |
|---|---|
| cap 13 example (lower polynomial 0; with 3 deleted 1 − I5 − I7 − I11 − I13) | asserts at the end of `check_head()` in p8_weights.py |
| k = 0.99978, β = 1.542, u0 = 0.74130, ε = 9·10^-8 | parameters (`K, CREDIT, UNIT, EPSILON` in p8_weights.py); `out/p8_weights.py.txt:1` prints the credit |
| 16 subsets, 65 checks | `out/p8_weights.py.txt:1` |
| X0 = u0/W(13) > 2.6357 > β | W(13) = 9/32 exactly, so u0/W(13) = 2.63573…; `assert credit < x` in `check_head()` |
| s < 4 at every head check | `assert s < 4` in `check_head()` |
| 5,761,454 odd primes below 10^8 | `out/p8_weights.py.txt:2`; `assert count == 5_761_454` |
| u0/W(p) > k log p for 13 ≤ p < 10^8 (sufficient for X_p ≥ k log p) | assert in `check_large_primes()` of p8_weights.py |
| X_p/log p > 0.99978001 > k for p ≥ 10^8, with X_p = W(x) log x/W(p) and W(x) log x ≥ (1−ε)C_* (Lemma 3.4) | `out/p8_weights.py.txt:3` (0.999780019342325); `out/check_revision.py.txt:11` |
| using u0 in the tail would give less than 0.99977 < k | `out/check_revision.py.txt:11` |
| (1−ε)C_* > u0 | `out/p8_weights.py.txt:2` (0.741308150643732) |
| ±ε relations in (3) of Lemma 3.4 | asserts in `fixed()` of p8_certificate.py |

## Section 5 (half-line)

| Number | Certified by |
|---|---|
| a, b, t1, t2, t3, ℓ | parameters in p8_certificate.py |
| O > 3.0115623596 | `out/p8_certificate.py.txt:1` (first value 3.0115623596187) |
| agreement to 1e-44 | `assert abs(direct-p.fixed()[0]) < 1e-44` in p8_crosscheck.py; `out/p8_crosscheck.py.txt:1` |
| 4 < t1/a, t/a < 6; 1 < (t−b)/a < 3 | asserts in `fixed()` |
| d1 < 0.000121077, d2 < 0.03670131 | `out/p8_certificate.py.txt:1` (4th and 5th values) |
| 512 grid, 0.37, 44 ≥ 43.1 | `GRID` in p8_density.py; `check_prime_tail` asserts; `input_ranges()` in check_revision.py |
| M < 1.5247971973 | `out/p8_certificate.py.txt:1` (2nd value 1.5247971972526) |
| H(t0) = 0 and H(1)+(t0−1)H′(1) = −0.0499487…, with t0 = 0.70653 | `out/check_revision.py.txt:1` |
| H′ has no jump; H″ ≤ C_2 = 1/(ab²); inequality (6) | proof of Lemma 5.1; signs of g′, g″, and the order a+2b < 3b < 1: asserts in `boundary_repair()`; consistency checks: `out/check_revision.py.txt:2` and `:5-7` |
| S < −2.61283, and it is the script's boundary coefficient | `out/p8_certificate.py.txt:1` (3rd value −2.6128383796344); `out/check_revision.py.txt:3-4` |
| [1.51905002, 1.51910045], 1.51922000 | consistency check at L = 469: `out/p8_crosscheck.py.txt:2-3` |
| σ < 3.31079495600, ν < 1.08500940162 | `out/p8_certificate.py.txt:2` |
| 4/3, 0.55, 1.32, η = 1/4, 2.64, 1.10, 2.001, 640 | asserts and constants in `fixed()`/`budget()` (`conductor_product < 1.32`, `eta*(Y/6).exp() > 2`, etc.) |
| slope O − G(1+ε)e^{2ℓ}M/(2t3) > 0 | `assert ordinary > G*(1+eps)*(2*ell).exp()*mass/(2*t3)` in `fixed()` |
| (1/2 − t_i/k)·467 > 5 | assert in `fixed()` |
| 467a = 43.008832 > 6; 467b/2 > 71; 467b/6 > 23 | `out/check_revision.py.txt:15` and arithmetic |
| log R_0 < 100 for L ≤ 640 | `out/check_revision.py.txt:10` |
| K4(468.438102) < −5.97e-10 | `out/p8_certificate.py.txt:8` |
| K4(468.438103) > 8.49e-10 | `out/p8_certificate.py.txt:9` |
| K6(640) > 0.0574981 / 0.0574981511 | `out/p8_certificate.py.txt:10` (0.05749815113464) |
| every Table 1 entry (charges rounded up, last column rigorous) | `out/check_revision.py.txt:16` and `table_one()`; unrounded values: `out/p8_certificate.py.txt:4-7` |
| 475, margin > 0.0014486 | `out/p8_certificate.py___one_piece.txt:2`; `out/p8_certificate.py.txt:11` |
| 735, margin > 1.1256e-5 | `out/p8_certificate.py___plain.txt:2`; `out/p8_certificate.py.txt:12` |

## Section 6 (closed interval)

| Number | Certified by |
|---|---|
| a = 47/500, b = 1/3, d = 17/100, 43, 1.086, ramps 1/5 and 1 | parameters in p12_certificate.py, p12_weights.py (`HEAD`), p12_triples.py (`RAMP`, `MASS`) |
| 0.9982; C_* > 0.74130753; ratio > 0.99834146; 10^6 | `out/p12_certificate.py.txt:2`; `assert seen == 78497` and `unit*inverse > SPEED*log p` in `coordinate()` |
| grid 8000, 4000, 1 + 1/1024, 2^-38, 24 | `GRID, DEPTH, GROWTH, SCALE`, `inject_every` in p12_weights.py |
| 2,472 and 3,079 slabs | `out/p12_certificate.py.txt:3` |
| 6(0.26 log m + 0.51) | `ordinary_price` in p12_certificate.py; constants asserted in `contours()` |
| D0 = 278637908·2^-38 | `out/p12_certificate.py.txt:4` (root scale 274877906944 = 2^38) |
| medium half-charge < 0.781238571 | `out/p12_certificate.py.txt:4` (0.7812385708540) |
| U_S = 120391711377·2^-38 | `out/p12_certificate.py.txt:4` |
| 1.084746175, 0.000490245, 8,192 parts, l = a − 1/1000, h = b − 1/1000 | `out/p12_certificate.py.txt:5`; `check_mass()` in p12_triples.py |
| J = 12/A + 5/A² | proof in Appendix C.2; consistency check with the exact TV(H_0′) of both windows: `out/check_revision.py.txt:13-14` |
| 0.98, 0.37, 19, 0.055(ν+22)^3, 143, 15/4 | proof in Appendix C; asserts in `check_spectrum()` of p12_triples.py |
| ordinary > 2.31603082783 | `out/p12_certificate.py.txt:6` (2.316030827837734) |
| switched < 2.29654307444 | `out/p12_certificate.py.txt:6` (2.296543074429599) |
| elementary < 0.00110777354 | `out/p12_certificate.py.txt:6` (0.001107773536579197) |
| CRT completion identity | text of Section 6.4; consistency check on finite examples: `complete_units()` in p12_checks.py |
| slab domination; 37 head entries per sweep, 24-slab groups | proof of Lemma A.1; its hypotheses tested on every call of the unmodified `table()`: `out/check_revision.py.txt:17-18`; consistency check on one example: `split_prime()` in p12_checks.py |

## Section 7

| Number | Certified by |
|---|---|
| 144–176 bits | `ctx.prec` in p8_weights.py (144), p8_density.py (160), p12_certificate.py (160, printed on `out/p12_certificate.py.txt:1`), p8_certificate.py (176) |
| about thirty seconds; nine Python files | measured 2026-11-29: complete run 29.9 s, peak memory 42 MB |

SHA-256 of the ancillary files: `anc/SHA256SUMS`.
