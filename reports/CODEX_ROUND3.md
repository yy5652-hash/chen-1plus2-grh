> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

PARTIAL RESULT
Under Dirichlet GRH, 102 closed-cell certificates prove the prime plus prime-or-squarefree-semiprime conclusion for every even N with 42.83 ≤ log N ≤ 120.
The independent audit above log N = 120 and the unconditional all-even problem remain open.

## The finite theorem

Let \(L=\log N\). The conclusion is \(N=p+r\) or \(N=p+rs\), with all displayed factors prime and \(r\ne s\) in the second case. The published Goldbach computation covers every even \(4\le N\le4\cdot10^{18}\), and \(e^{42.83}<4\cdot10^{18}\). Together these results give the same conclusion under Dirichlet GRH for **every even \(4\le N\le e^{120}\)**. The finite computation below the join is an external input. The public all-even project already claims this whole interval. [Finite Goldbach verification](https://doi.org/10.1090/S0025-5718-2013-02787-1) · [Pinned public Section 4](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/tree/d5de7d8279fa276736c7413eae9557bd59670378/section-4)

Round 2 covered \(58\le L\le60\) independently. We change the ordinary sieve outside its small-prime head to one-sided Buchstab iteration with a choice of the zero lower bound at each branch. We also bound the newly possible all-large triples directly by a cube of reciprocal-prime masses. With moving cutoffs the two bounds give one contiguous extension in both directions. No numerical column or program from the public verifier enters the calculation. This verifies the conclusion on the covered range. The original author's individual column bounds remain separate audit questions.

## Ordinary sieve with branchwise truncation

On a closed cell \([a,b]\), write \(z=e^Z,\ y=e^Y,\ H_0=\prod_{3\le p\le47}p,\ X=N/6\), where the product uses primes. Take nonnegative ordinary weights \(\Lambda(t)(t/N)(1-t/N)\) on \(t<N,\ (t,NH_0)=1\), and put \(m=N-t\). The deletion is common to all ordinary terms. For odd primes use \(g_N(p)=\mathbf1_{p\nmid N}/(p-1)\), \(V_N(s)=\prod_{3\le p\le s}(1-g_N(p))\), and \(V(s)\) for the same product with every odd prime retained. Put \(v=V(z)\). All displayed budgets are in units \(XV_N(z)\).

Consider one progression \(Q=1\), or a bin of progressions \(Q=q^e\), \(e=1,2,\ q>z\). Let \(n\) be the total bin count and \(H\ge\sum_Q1/\varphi(Q)\) over the **full** bin. Use \(n=H=1\) for \(Q=1\) and discard empty bins. Only \(Q\) coprime to \(N\) contribute to the true main term. For an outer prefix \(w\) made of distinct primes above 47, coprime to \(N\) and to the \(Q\)'s, set \(h=H/\varphi(w)\). Let \(S_j(w)\) be the summed sequence where \(Qw\mid m\) and all primes through \(p_j\) have been sifted out of \(m\). All primes in \(w\) exceed \(p_j\). Its model main term is
\[
 M_j(w)=X V_N(p_j)\sum_{(Q,N)=1} 1/\varphi(Qw).
\]
The initial index is the head, \(p_0=47\). Seek upper bounds \(U_j,D_j\) for \((S_j-M_j)/(XV_N(z)h)\) and its negative. An integer state \(k\) bounds \(\log(Qw)\le k/32\) and \(n/h\le e^{k/32}\). At the root use \(k=0\) or \(k=4ej_q\), where \(j_q=\lceil8\log q\rceil\) is constant on the bin. The count inequality follows because every \(1/\varphi(Q)\ge e^{-ej_q/8}\). An outer prime spends \(c_p=\lceil32\log p\rceil\), sufficient for both multipliers \(p\) and \(p-1\).

**Head estimate.** Use the reviewed signed Rosser head supports with capacities \(0,4,\ldots,192\), allowing a lower rule only at capacity at least \(\lceil8\log47\rceil\). For one rule let \(C_u=\sum_{u\mid d}\lambda(d)/\varphi(d)\) over head moduli, \(P_u=\prod_{p\mid u}(p-2)\), \(A=\sum P_u|C_u|\), \(B=\sum P_u|C_u|\lceil8\log u\rceil\), with log tick zero for \(u=1\). The all-prime signed sum is \(s=\sum_d\lambda(d)/\varphi(d)\). The appropriate one-sided main loss is at most \(|s-V(47)|/v\). Indeed the relative head gap increases in each \(g_N(p)\) by the reviewed Rosser recursion, and \(V_N(47)/V_N(z)\le V(47)/v\) by cancelling the common factors. [Round 2, pointwise and ordinary estimates](CODEX_ROUND2.md) · [Round 2 referee](REVIEW_of_CODEX_ROUND2.md)

Write \(c=0.254602,\ d=0.09378,\ K=k/32,\ E=e^{-a/2}\). The additional normalized character fee is at most
\[
 \frac{6E}{v}\left[e^K\left\{(\max(0,cK-d)+5000E)A+cB/8\right\}+(7/12)A\right].
\]
To obtain it, apply the Round 1 quadratic zero-sum majorant \(c\log f-d+(7/12)\mathbf1_{f=1}\) to the primitive character inducing each term. The conductor is at most \(Qwu\). The nonpole upper cost at \(u\) is nonnegative and nondecreasing in \(u\) under multiplication by an added head prime. Multiplication by \(P_u/\varphi(u)\) preserves the deletion condition \(F(pu)\ge F(u)/p\) of Round 2. Orthogonality over \(Qw\) pays at most one fee per head character per \(Q\), and \(n/h\le e^K\). [Quadratic zero-sum proof and exact pole coefficient](CODEX_ROUND1.md)

The \(7/12\) term in the zero-sum bound occurs only for the principal character on \(Qw\) and the trivial head conductor. Thus its outside weight is \(\sum_{(Q,N)=1}1/\varphi(Qw)\le h\). After any head deletion its coefficient is \(|C'_1|\). Apply the same deletion inequality with \(F(u)=1/u\). The undeleted majorant is \(\sum_u\varphi(u)|C_u|/u\le A\), since \(1/p\le(p-2)/(p-1)\) on each head prime. The factor \(\prod_{p\mid\gcd(N,H_0)}(1-1/(p-1))\) available in \(1/V_N(z)\) supplies the deletion discount. The main pole at \(s=1\) has already supplied \(X\). This explains the separate \(7A/12\) term.

Every accepted outer log state is at most \(3a/5+4\le76\). The head support costs at most 24 more, so \(\log f\le100\). On the line \(\Re s=-1/2\) use the Round 2 bound \(\log f+2\log(4+|t|)+20\) and the integrable denominator \(t^2+1/4\). With \(\log f\le100\) its normalized integral before the factor \(N^{-1/2}\) is below 150 (split at \(|t|=1\), use \(\log(4+t)\le\log5+\log t\) for \(t\ge1\)). The shifted integral costs less than 1 in absolute units and the possible trivial zero costs at most \(1/2\). Deleting chains costs at most \(b/4\) each. There are at most \(1+b/\log3\) primes from \(N\), 14 from the head, one from \(Q\), and \(76/\log47\) from \(w\). The total on \(b\le120\) is below 5000, including both contour allowances. This verifies the enlarged domain of the ordinary GRH fee.

**Buchstab step.** For \(p=p_j>47\) put \(R_j=V(p_j)/v\), \(R_0=V(47)/v\). Use the least upper or lower head bound at each initial state. With \(k'=k+c_p\), the following updates use the arrays at \(j-1\) on every right-hand side.
\[
 U_j(k)=U_{j-1}(k)+\frac{\min(D_{j-1}(k'),R_{j-1})}{p-1},\quad
 D_j(k)=\min\left(R_j,\ D_{j-1}(k)+\frac{U_{j-1}(k')}{p-1}\right).
\]
Indeed \(S_j(w)=S_{j-1}(w)-S_{j-1}(wp)\) when \(p\nmid N\). The main terms obey the same identity and the child normalization is \(h/(p-1)\). Nonnegativity gives the independent lower bound zero, with loss at most \(V_N(p_j)/V_N(z)\le R_j\). For \(p\mid N\) the progression and its model main term both stay fixed. The previous deviations still apply and the new cap \(R_j\) is valid in its own right. If \(k'>\lfloor32(3a/5+4)\rfloor\), use only \(R_{j-1}\) for the upper step's child and \(R_j\) for the entire lower step. This inductively proves the bounds for every allowed \(N\), even when the best truncations differ from branch to branch. The implementation takes ceilings in integer arithmetic for every division by \(p-1\).

The root lower count is at least \(1-D(0)\). A root bin upper count is at most \(H(1+U(4ej_q))\). Subtract half the \(e=1\) bins through \(Y\) and the \(e=2\) bins through log 12. Small bin masses below log \(11/2\) are exact rational sums enclosed by Arb, and the next bins use the independent Round 2 segmented count. Above \(165/8\) the harmonic bound suffices. On \((l,r]\) use \(\sum1/(p-1)\le(1-e^{-l})^{-1}\sum1/p\), with the latter bounded by the reviewed RH estimate. Charge the remaining squares by \(b/(3v\lfloor e^{12}\rfloor)\) and the combined sampling, proper-power and unit terms by \(9ae^{-a/2}/(2v)\), as in Round 2. The result is the ordinary budget \(O\).

## Switched terms and referee fixes

For squarefree survivors with at least four prime factors, \(b<Z+3Y\) forces at least two factors into \((z,y]\). The coefficient \(1-\tfrac12\#\{\text{medium prime factors}\}\) is then nonpositive. The ordinary square subtraction handles repeated factors. The only positive false triples are distinct triples with one medium factor (coefficient \(1/2\)) or none (coefficient 1). For the first family restrict the distinguished \(\log q\) to \((Z,\min(Y,b-2Y)]\). Use the two complementary windows, quadratic logarithm majorant, principal convolution, spectral envelopes and effective-modulus summation proved in Round 2, with the cell's \(Z,Y\) and three capacities as given by the script.

In **both** smoothed families impose \((q,N)=(r,N)=(s,N)=1\), including the ramps. This follows on genuine triples from \((N-qrs,N)=1\). After charging the original prime endpoints below the group's cutoff, sieve the integer \(t=N-qrs\) before expanding in characters. The principal density is \(\mathbf1_{(d,Nqrs)=1}/\varphi(d)\). It is permissible to drop the coprimality restriction in the positive principal integral after bounding that density. The character sums retain the restriction and charge omitted prime divisors. Prime endpoints count unique original sorted triples, giving \(E_{\rm end}\le\sum_i6b\exp(2(s_i-a))/v\) where \(s_i=\lfloor(k_i-1)/3\rfloor/8\).

The cumulative reciprocal-prime discrepancy bound used for the two large factors holds at log abscissa \(u\ge\log 24.4\), with error \(3u e^{-u/2}/25\). Both lower endpoints, including the extended \(Y_0=Y-0.01\), are in range. Extend restricted test functions by zero before integration by parts so endpoint jumps enter the variation. The smaller bin estimates use exact prime sums through log 12 and the two explicit RH bounds above that. The code also checks \(b-Z<4Y_0\) for monotonicity of the convolution kernel and \(Z\le s_i<Y-0.025\) for every individual group. [Lee–Nosal, Theorem 1.2 and Corollary 1.3](https://arxiv.org/html/2312.05628)

For the spacing inequality the all-character squared norm is exactly \(\varphi(d)^{-1}\sum_{\chi\bmod d}|\sum_{(p,d)=1,\ (p,N)=1}a_p\chi(p)|^2\). Nonzero off-diagonal terms for odd eligible primes are separated by \(2d\). The primitive projector, the \(D,C\) factors, and the deletion comparison are taken before binning. The prime sums in the character and principal terms refer to the same extended sequence. These specifications incorporate the Round 2 referee's three requested changes. Its capacity tests, endpoint conventions and the five Round 1 clarifications in the reviewed report also apply.

For the switched principal multiplier one can compute all signed upper local sums simultaneously. Group odd primes by tick \(j=\lceil8\log p\rceil\), form the elementary symmetric sums \(e_t\) of \(1/(p-1)\) in each group, and take \(t\) factors with coefficient \((-1)^t e_t\). Test each of the \(t\) consecutive steps at costs \(k,k-j,\ldots\) against the corresponding upper/lower capacity test, then use the old state of the resulting parity. The empty choice retains the old signed sum. This is expansion by the number of equal-tick primes, so induction gives precisely the Rosser local sum. An upper root of capacity \(k\) cannot include a first prime with \(3j\ge k\), hence its signed value stabilizes at the intrinsic cutoff. At the actual densities, the signed upper sum divided by \(V_N(z)\) factors into its relative upper factor and \(V_{Nqrs}(e^{s_i})/V_N(z)\). The first factor is bounded by the all-prime relative factor by gap monotonicity. Multiplying the all-prime signed sum by \(1/v\) therefore leaves just the interval deletion correction for \(N\) and the separate possible \(q\)-factor. The longest affordable initial prime segment bounds the former as in Round 2. This recomputes the multiplier for each moving \(Z\).

**All-large triples.** Their contribution vanishes if \(b\le3Y\). Otherwise, remove the primality condition on \(N-qrs\) for this upper estimate and majorize \(\log(N-qrs)\) on the original prime endpoints by \(b\). Every genuine triple has six orderings. For \(t=L-\log(qrs)\ge0\) put \(f(t)=e^{-2t}(1-e^{-t})\). With \(x=qrs/N\), the identity \(x(1-x)/N=f(t)/(qrs)\) bounds the normalized charge by
\[
 \frac b v\sum_{q,r,s>y}\frac{f(L-\log(qrs))}{qrs},\qquad f(t)=0\quad(t<0).
\]
All sums here are ordered prime sums. Allowing repeats and primes dividing \(N\) only increases this particular majorant. No endpoint or nonprincipal-character cost is needed for this family.

Let \(D=b-3Y>0,\ h=1/16\). All three log surpluses over \(Y\) lie in \([0,D]\). Bound each bin's reciprocal mass by \(m_j\) rounded up to the \(10^{-62}\) grid, including the clipped final bin. For degree \(d\) in \((\sum m_j x^j)^3\), set \(t_0=\max(0,a-3Y-(d+3)h),\ t_1=D-dh\). Degrees with \(t_1\le0\) contribute zero. On the remainder use \(\min(4/27,e^{-2t_0}(1-e^{-t_1}))\), by the maximum of \(x^2(1-x)\) and monotonicity of the two factors separately. Multiply the integer polynomial coefficients by these heights and by \(b/v\), with the three denominator powers restored. This gives the charge \(T\) uniformly over the whole cell, including across \(L=3Y\).

## Certificate and extent of the check

Write \(P,C\) for the one-medium switched principal and character upper costs. After the endpoint charge, every term in \(M=O-P-C-E_{\rm end}-T\) is directed in the required direction. A positive \(M\) forces a prime \(t\) with \(m=N-t\ge2\) prime or squarefree semiprime by the pointwise reduction. Each row below gives a strict lower bound for all even integers in the indicated range.

| Closed range in \(L\) | Cells | Weakest cell | Normalized margin \(>\) |
|---|---:|---|---:|
| [42.83,43] | 1 | [42.83,43] | 0.003270944985 |
| [43,49] | 24 | [43,43.25] | 0.000487449144 |
| [49,55] | 12 | [49,49.5] | 0.009068234226 |
| [55,60] | 5 | [55,56] | 0.000793649112 |
| [60,63] | 3 | [61,62] | 0.004470479652 |
| [63,75] | 12 | [64,65] | 0.009523155794 |
| [75,90] | 15 | [89,90] | 0.007586884785 |
| [90,105] | 15 | [104,105] | 0.003668635701 |
| [105,120] | 15 | [119,120] | 0.000115238443 |

On \([61,62]\), the fixed \(Y=165/8\) crosses \(3Y=61.875\) and \(T<0.000004070324\). On \([62,63]\), \(Y=83/4\), \(T<0.000609288191\) and \(M>0.004669897495\). On \([119,120]\), \(Z=87/8,\ Y=327/8\) and the switched capacities are \(367,357,349\). Its exact directed lower numerator over \(10^{62}\) is

~~~text
11523844300912294088133507269086616420286975083904552447684
~~~

The cover contains the archived bridge, 1,387 complete nominal cells from the 2,019-cell middle cover, and the initial portion of one more cell crossing 120. This count uses the pinned rational cover commands only. No archived checksums, margins or intermediate estimates are accepted as numerical inputs to the theorem. [Archived partitions](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/commands.txt)

Run in this directory with the local Python 3.12 environment and python-flint 0.9.0.

~~~sh
python3 -B codex3_certificate.py
python3 -B codex3_checks.py
python3 -B codex_kernel.py
~~~

All three commands exited zero. The certificate ran without a niceness adjustment. It checks adjoining rational endpoints and positivity for every row. The new computations use 384-bit Arb, integer prime counts and signed subset sums. For each directed ceiling the code takes Arb's upper dyadic endpoint \(m2^e\), multiplies by \(10^{62}\) and rounds with integer arithmetic. It installs this conversion in the reused spectral helper for this process. This handles exact grid boundaries. The SHA-256 of the canonical 102-row stream, including each cell's parameters and six directed integers, is

~~~text
3f4032a2cb5d26bbc1fe402e2ea1052eabd4ed4460b18a45c926169acd18a195
~~~

The separate checks enumerate exact positive toy measures under every deletion mask, verify both Buchstab inequalities including out-of-range children, enumerate Rosser subsets directly, and count distinct prime triples with rational weights at three small integers. They also check the overlap with \(4\cdot10^{18}\). An independent adversarial reading examined the deletion and truncation inequalities, the head-pole fee, the enlarged chain bound and the six-ordering factor. A separate exact-integer enumeration matched the grouped signed recurrence in all 282 upper/lower states at capacities 0 through 140 using odd primes through 53, including the equal-tick pair 43 and 47. The mathematical proof supplies uniformity in \(N\). The finite tests exercise the recursions. There is no Lean formalization of this certificate. Context7 reported its monthly quota. The dyadic endpoint API was checked against the tagged implementation. [python-flint 0.9.0](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

## Short novelty re-check, 2026-11-28

The public repository still pointed to d5de7d8279fa276736c7413eae9557bd59670378 at the check. Its Section 4 already uses complementary prime smoothing, signed conductor folding, stopping prefixes, an exact ordinary upper support, and a switched family for zero-medium triples. Buchstab iteration and optimization of sieve truncations also have a long literature. The contribution claimed here is the independently checkable finite certificate, its one-sided costs for both ordinary signs with a common head-pole bound, and the direct cube bound actually used across the transition. [Public analytic bounds, §§4.3 and 4.17](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/analytic-bounds.tex) · [Iwaniec–van de Lune–te Riele](https://doi.org/10.1016/1385-7258(80)90041-4) · [Brady, *Sieves and iteration rules*](https://www.notzeb.com/phd-thesis.pdf)

Searches for “Chen Goldbach explicit sieve Buchstab tree optimal truncation”, “ordered reciprocal prime convolution”, and the all-even archive with “independent audit” covered arXiv and web-indexed results from Zenodo, GitHub including openai/math, Hexagon, OpenReview, Preprints.org, ResearchGate, Scholar and author-hosted material. No matching external replay of this certificate surfaced. This is a limited search and establishes no priority.

For comparison, the Bordignon–Starichkova journal GRH threshold is \(\exp(\exp(14))\). A 2026 preprint reports \(13.375\) with its stated explicit hypotheses. The published unconditional BJS exponent is \(32.7\). A separate 2026 deposit claims \(29.28\) unconditionally and merits checking before any future unconditional novelty claim. Neither 2026 proof was validated here. [GRH journal paper](https://doi.org/10.1007/s11139-024-00866-x) · [Conditional preprint](https://hexagonmath.org/2610.00560v4) · [BJS](https://arxiv.org/abs/2207.09452) · [Unconditional preprint deposit](https://doi.org/10.5281/zenodo.21453265)

The first uncovered abscissae in this independent audit are immediately above 120. In the weakest certified cell the principal subtraction already consumes more than 99.9% of the ordinary budget. A next test on \([120,121]\) is to tighten the one-medium principal convolution by enclosing \(K'\) on each quadrature step and integrating the resulting linear upper bound against the exponential weight. This targets the largest subtraction directly. The present result supplies neither a counterexample nor an unconditional threshold improvement.
