> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

CERTIFIED UNDER DIRICHLET GRH — LOW RANGE
Every even N with 42.83 ≤ log N ≤ 60 is a prime plus a prime or a product of two distinct primes. Four closed intervals suffice. The extension relative to Round 2 is [42.83,58).
This settles the assigned low range. A proof across the rest of the STEP 1 range and an independent review of this construction remain separate work.

## Result and loss budget

Put \(L=\log N\), \(X=N/6\), \(g_p=1/(p-1)\) for odd primes, and \(V_N(z)=\prod_{3\le p\le z,\,p\nmid N}(1-g_p)\). All margins are in units of \(XV_N(z)\). The resulting lower bound is for the sum of \((\log p)(p/N)(1-p/N)\) over qualifying prime summands. For each panel the right-hand column bounds that sum throughout its closed interval. The two endpoint checks suffice by convexity, proved below.

| Closed range of L | Z | Y | Reference fractions \(f_0,f_1\) | Left margin > | Right margin > | Whole panel > |
|---|---:|---:|---|---:|---:|---:|
| [42.83, 47] | 4.5 | 15.875 | 3/20, 27/40 | 0.007559806 | 0.008507510 | **0.007559806** |
| [47, 51.25] | 5 | 17.25 | 1/4, 7/10 | 0.006585949 | 0.006454878 | **0.006454878** |
| [51.25, 55.5] | 5.375 | 18.625 | 1/5, 5/8 | 0.007147869 | 0.007276070 | **0.007147869** |
| [55.5, 60] | 5.8125 | 20.25 | 1/5, 5/8 | 0.004528144 | 0.004012498 | **0.004012498** |

Selected endpoint budgets below are rounded upwards. The ordinary truncation column includes the lower sieve and the first-power subtraction. Finite squares include their own truncation and progression fees. The small switched-prime endpoint is below \(10^{-21}\) in every row.

| Panel and endpoint | Ideal medium half-weight | Ordinary truncation | Ordinary GRH fee | Finite squares | Elementary tail | Switched principal | Switched character |
|---|---:|---:|---:|---:|---:|---:|---:|
| [42.83, 47] at 42.83 | 0.617859 | 0.158488 | 0.104653 | 0.002259 | 0.000279 | 0.097459 | 0.011446 |
| [42.83, 47] at 47 | 0.617859 | 0.114052 | 0.026314 | 0.001359 | 0.000306 | 0.230044 | 0.001562 |
| [47, 51.25] at 51.25 | 0.615350 | 0.117924 | 0.024786 | 0.000766 | 0.000359 | 0.233067 | 0.001297 |
| [55.5, 60] at 55.5 | 0.620798 | 0.167236 | 0.082338 | 0.000327 | 0.000449 | 0.113937 | 0.010391 |
| [55.5, 60] at 60 | 0.620798 | 0.132745 | 0.018404 | 0.000284 | 0.000486 | 0.222090 | 0.001184 |

At the verification bridge, the half-weight on distinct medium primes consumes 0.618 of the unit budget. The chosen finite sieve adds 0.1585 in truncation and 0.1047 in ordinary progression error. At the right ends of the panels the switched principal triple count takes 0.222–0.234, while the switched character remainder is below 0.0021. Across the entire assigned range the finite squares, square tail, proper powers and unit complement **together cost less than 0.002829**. For this last uniform comparison the driver takes the larger endpoint coefficient of each finite-square component, bounds the exponential by 1, and bounds the two elementary terms separately. These are upper bounds for losses in this proof. The actual representation count can be larger.

The weakest certified endpoint is \(L=60\). The common margin is at least \(4012498809389305302812/10^{24}>0.004012498809\). In particular the unweighted number of qualifying prime summands is at least \((2/3)(0.004012498809)NV_N(z)/L\) on its panel, since a prime contributes at most \(L/4\).

For an illustration of the small-prime cancellation, take the exact head \(3,5,7,11\). Summing the absolute sieve errors of its 16 inclusion–exclusion terms separately gives character mass 16. Grouping by primitive conductor first gives exactly \(16(1/2)(3/4)(5/6)(9/10)=9/2\). The factor \(32/9\) arises before any improvement to a zero estimate. The underlying ordinary sieve still has dimension one. The ideal medium loss comes from the chosen Chen half-weight and cutoffs. The additional truncation and progression costs measure how closely this particular finite sieve can realize that ideal.

## Pointwise weight and squares

On a panel \([a,b]\), write \(z=e^Z,y=e^Y\). Start with \(1\le n<N\), \((n,N\prod_{3\le p\le z}p)=1\), weight \(\Lambda(n)(n/N)(1-n/N)\), and complement \(m=N-n\). Sift primes through \(z\) from \(m\). Give a surviving complement weight \(1-\frac12\#\{z<q\le y:q\mid m\}\) over primes. Subtract \(1/2\) per square divisor \(q^2\mid m\) for \(z<q\le y\), and 1 per square for \(q>y\). A square with medium root has already lost half a unit at its first power. Every nonsquarefree complement consequently has coefficient at most zero. Since \(3Y>b\), a squarefree triple has a medium factor. Since \(Z+3Y>b\), four or more factors include at least two medium factors. The only unwanted positive squarefree composites are triples with a unique medium factor \(q\) and two distinct primes \(r,s>y\). Deduct the ordered pair sum with coefficient \(1/4\). Deduct all proper prime-power summands and the unit complement. Positivity gives the claim.

Handle square roots through \(Q=e^{12}\) by the ordinary upper sieve. For larger roots the cofactor of \(q^2\) is coprime to 6. The quadratic sampling lemma on those residue classes gives at most \(N/(18q^2)+1/4\) before multiplication by \(L\). Split the large-root cost as a half-tail above \(Q\) and a second half-tail above \(y\). With \(v=\prod_{3\le p\le z}(1-g_p)\), the entire remaining elementary charge is at most
\[
 \frac{L}{6v}\left(\frac1{\lfloor e^{12}\rfloor}+\frac1{\lfloor e^Y\rfloor}\right)
 +\frac{9L}{2v}e^{-L/2}.
\]
The last term covers all sampling errors, proper powers and the unit complement. The two half-tails together use at most one full sampling allowance per root. [Quadratic sampling lemma and proof](CODEX_ROUND1.md) · [Independent residue-class check](REVIEW_of_CODEX_ROUND1.md)

## Ordinary sieve with a variable stopping rule

For an outer modulus \(m_0\) coprime to \(N\), let \(S_i(m_0)\) be the weighted sum in the class \(n\equiv N\pmod {m_0}\) with the first \(i\) eligible sieve primes excluded from \(N-n\). Use units \(XV_N(z)/\varphi(m_0)\). The local center before normalization is \(XV_{i,N}/\varphi(m_0)\). A state with \(k/32\ge\log m_0\) stores an upper and a lower deviation. For the next prime \(p\nmid Nm_0\),
\[
 S_i(m_0)=S_{i-1}(m_0)-S_{i-1}(pm_0).
\]
Thus the upper deviation adds \(1/(p-1)\) times the earlier lower deviation at tick \(k+\lceil32\log p\rceil\). Reverse the signs for the lower deviation. If \(p\mid N\) the second sum vanishes. The numerical recurrence majorizes both cases. Zero is always a lower bound. Beyond log modulus 36 use this bound on the child for the upper estimate and on the parent for the lower estimate. The trivial normalized downward deviation is at most \(V_i/v\), where \(V_i\) uses all odd primes of the prefix.

At **every** prefix two other choices are available.

1. Sift all prefix primes exactly when their product has log below 54. In the complete head \(H\), each conductor subset has the same absolute Fourier coefficient after multiplication by its primitive character count, namely \(V_H\). Total mass and log moment are \(2^{|H|}V_H\) and \(2^{|H|}V_H\sum_{p\in H}\log(p)/2\).
2. Sift an initial head exactly and apply Bonferroni of degree \(d\le5\) to the remaining prefix \(T\), with even degrees above and odd degrees below. Retain these choices when \(\sum_Tg_p<1\) and \(\log\prod_Hp+d\log(\max T)<54\). For a tail conductor \(u\), its folded coefficient has sign \((-1)^{\omega(u)}\). Indeed the residual alternating elementary-symmetric sum begins with 1 and its successive terms decrease when \(\sum_T g_p<1\). Interchange the finite divisor sums. With \(b_p=(p-3)/(p-1)\), the absolute tail mass and marked log moment become
\[
 M_d=\sum_{I\subset T,\,|I|\le d}\prod_{p\in I}b_p,\qquad
 J_d=\sum_{I\subset T,\,|I|\le d}\sum_{p\in I}(1-g_p)\log p\prod_{r\in I\setminus\{p\}}b_r .
\]
These nonnegative symmetric sums decrease on deleting primes. The local main coefficient is \(V_H\sum_{j=0}^d(-1)^j e_j(g_T)\). Its signed excess relative to the exact product is bounded by the all-prime calculation after normalization. To see the monotonicity, condition on one Bernoulli divisor event. For an upper polynomial \(P(k)\), adding a density \(g\) increases its ratio to survival by \(g\,\mathbb E P(k+1)/[(1-g)V_T]\ge0\). The sign reverses for a lower polynomial. The remaining volume ratio \(V_{i,N}/V_N(z)\) is bounded by \(V_i/v\). The same volume comparison applies to the exact head ratio in the character fee.

For the quadratic weight the Mellin kernel is \(N^s/((s+1)(s+2))\). Under Dirichlet GRH the nontrivial-zero sum for a primitive character of conductor \(f\) costs at most \(\sqrt N(0.254602\log f-0.09378+(7/12)\mathbf1_{f=1})\). In a medium or square bin, average over all characters of the fixed outer prime power \(q^e\), \(e=1,2\), before bounding the zero sums. Then the intercept can be replaced by \(-0.29718\). The other conductor factors are coprime to \(q\). The parities are balanced. Away from powers of \(q\), twist orthogonality keeps only prime powers congruent to 1 modulo \(q^e\). At powers of \(q\) only the trivial outer twist can contribute. The estimate for \(q\ge59\) in P2 therefore also bounds the average at \(q^2\). There is only one globally principal character. Both three-resolvent constants are recomputed by Arb in the driver. [Individual-character proof](CODEX_ROUND1.md) · [Averaging argument and numerical constants](CODEX_P2.md) · [Dirichlet functional equation](https://dlmf.nist.gov/25.15)

Here \(\log f\le36+54=90\). The common deletion of primes from the ordinary sequence makes the imprimitive extensions agree inside each signed head sum. Allow 10,000 in unnormalized units per character beyond the nontrivial zeros. Indeed each deleted chain costs at most \(L/4\), there are at most \(60/\log2+90/\log2+\pi(e^6)\) roots, and the residue at zero costs at most \(1/2\). On the line \(\Re s=-1/2\) use \(|L'/L|\le90+2\log(4+|t|)+20\) and \(|(s+1)(s+2)|^{-1}\le(t^2+1/4)^{-1}\). The integrated error is below \(200/\sqrt N<1\). [Contour and chain estimates](CODEX_ROUND2.md) · [Digamma integral](https://dlmf.nist.gov/5.9)

Multiply the progression fee by \(6e^{-L/2}\varphi(m_0)\) with the appropriate normalized head mass. In the code \(\varphi(m_0)\le e^{k/32}\) and the clipped intercept is \(\max(0,0.254602 k/32-\iota)\). Add the head and tail log moments and use \(10^4e^{-a/2}\) inside the fee. The pole has no \(\varphi(m_0)\) multiplier after averaging. Its remaining tail coefficient is at most 1 for all retained Bonferroni choices. Keep the main-term deviation and the progression fee in separate integer accumulators, including at every minimum. With choices frozen at a reference log \(u\), their certified form is \(G+E e^{-(L-u)/2}\).

For example, put \(t=k/32\), \(\beta=0.254602\), \(B(t)=\max(0,\beta t-\iota)+10^4 e^{-a/2}\), and write \(P_H=\prod_{p\in H}p\). At reference log \(u\) one valid block fee is
\[
 6e^{-u/2}\frac{V_H}{v}\left[
   2^{|H|}e^t\{(B(t)+\tfrac12\beta\log P_H)M_d+\beta J_d\}+\frac7{12}
 \right].
\]
This also covers the exact-prefix formula by taking the tail empty. Once the mask is fixed, every term here scales by \(e^{-(L-u)/2}\). The floor on the intercept was used before the conductor sum, making each error coefficient nonnegative.

For the half-upper sum weight the chosen errors by \(1/[2(q-1)]\), and for the finite squares by \(1/[2q(q-1)]\). The table of odd primes through \(\lfloor e^{19}\rfloor\) comes from Eratosthenes. Reciprocals are rounded down onto a \(2^{-64}\) grid and an upper endpoint adds one unit per prime. In each \(1/32\) log bin the decreasing factor converting \(1/q\) to either density is bounded at its left endpoint. Above log 19 use cumulative prime masses and a nondecreasing majorant for the bin heights, so each positive height increment pays one suffix mass. The RH discrepancy comes from the explicit theta and harmonic bounds. [Prime-mass construction](CODEX_P3.md) · [Lee–Nosal, Theorem 1.2 and Corollary 1.3](https://arxiv.org/html/2312.05628v4)

## A common window for both large primes

Set \(T=Y-1/100\). Split \(Z<\log q\le b-2Y\) into five groups with endpoints given in the driver. For a group beginning at \(l\), use **the same trapezoid** on both \(\log r\) and \(\log s\). It is 1 on \([Y,b-l-Y+1/100]\), rises across the preceding \(1/100\), and falls across the following \(4/5\). Every original ordered pair is covered. Keep \((qrs,N)=1\) in the principal and character sums. Sift the prospective prime \(N-qrs\) with an exact initial head followed by a degree-two Bonferroni polynomial through a prime \(c<e^l,e^T\), omitting divisors of \(N\). Hence all three prime variables are coprime to the entire sieve modulus. If \(c>z\), the weighted charge for original prime summands at most \(c\) is at most \(6Lc^2e^{-2L}/v\) by unique factorization of the original sorted triple. For \(c\le z\) the common ordinary deletion already removes them.

The principal multiplier is at most \((1-e_1(g_{\mathcal T})+e_2(g_{\mathcal T}))/V_{\mathcal T}\) times an upper bound for \(V_N(c)/V_N(z)\), with \(\mathcal T\) the Bonferroni tail of primes. If \(c<z\), use \(V(c)/V(z)\). Above \(z\) remove the smallest consecutive odd primes whose product fits within \(e^b/2\) before taking the remaining survival product. This maximizes the possible ratio because smaller primes are both cheaper to divide \(N\) and give the largest missing factors.

For the principal term put \(W_b(x)=x(1-x)(1-\sum_{j=1}^4x^j/(bj))\) on \([0,1]\). It majorizes \(x(1-x)\log(N(1-x))/L\) on the relevant endpoints. Its reciprocal-prime kernel is \(F_b(w)=e^{-w}W_b(e^{-w})\) for \(w\ge0\), zero otherwise. Replacing each trapezoid by the cutoff at \(T\) and convolving the two continuous reciprocal densities gives
\[
 K(s)=\frac{2}{s}\log\frac{s-T}{T}\ \ (s\ge2T),\qquad K(s)=0\ \ (s<2T).
\]
For a first-factor bin starting at \(x\), put \(v_*=b-x\). Use zero if \(v_*\le2T\). Let \(\epsilon\) bound the surplus over \(dt/t\) on every subinterval of \([T,v_*-T]\). Transferring the two prime measures to integrals costs at most
\[
 \min(4/27,v_*-2T)\,\epsilon\,[2\log((v_*-T)/T)+\epsilon].
\]
Each superlevel set of a shifted, truncated \(F_b\) is an interval. This follows from log-concavity in \(e^{-w}\) of the three positive factors in \(F_b\). Apply the interval bound by layer cake, then interchange integrations for the second transfer. The two outer masses are bounded by the continuous log mass plus \(\epsilon\) and the continuous log mass, respectively. [Harmonic discrepancy and double transfer](CODEX_P3.md)

The numerical certificate preserves the dependence on the **same** \(L\) in the ordinary and principal bounds. On \([2T,b-Z]\), \(K'>0\) and \(K''<0\), since \(b-Z<7T/2\) and \(s/(s-T)>\log((s-T)/T)\). At
\[
 s_0=\max(2T,(a+b)/2-x-3/4)
\]
extend the tangent by taking its positive part. This bounds the zero-extended kernel at every smaller or larger argument encountered. For \(H=[K(s_0)+K'(s_0)(L-x-s_0)]_+\) and \(d=H/K'(s_0)\), integrate
\[
 H\int_0^d F_b(w)\,dw-K'(s_0)\int_0^d w F_b(w)\,dw.
\]
Both moments are finite sums of exponential primitives. The integrand prior to integration is \(F_b(w)\) times the positive part of an increasing affine function of \(L\). The integral is therefore nonnegative, increasing and convex. It also majorizes any actual log prime in the bin, by monotonicity. Multiply by its upper reciprocal mass, the principal multiplier and \(3L/2\). Multiplication by positive \(L\) preserves convexity for this increasing function. The discrepancy allowance is constant before the same multiplication. The first-factor integration mesh is at most \(1/24\). It discretizes a prime integral, not the asserted range of \(L\).

For the character term use the Round 2 primitive-projector and smooth-window lemmas with the symmetric rectangle. More explicitly, write \(C_u=\sum_{u\mid d}\lambda_d/\varphi(d)\), \(D_u=\prod_{p\mid u}(p-2)/(p-1)\), and \(m_u=\prod_{p\mid u}p(p-2)/(2p-3)\). For either prime window its squared norm under \(\varphi(u)^{-1}\sum_{\chi\bmod u}^{*}\) is bounded by \(D_u(H+B/m_u)\). Here \(H\) bounds the diagonal sum of squared coefficients, and \(B\) bounds the off-diagonal spacing integral. The code uses both the decreasing companion integral and the span bound \(H(e^{\rm top}-e^{\rm bottom})/2\). On the rising ramp use the constant upper height 1 in this norm. The smooth pointwise envelope retains both actual ramps.

Let \(J\) integrate the smooth GRH prime envelope against the absolute quadratic Mellin kernel, and \(J_2\) integrate its square. At conductor \(u>1\) the cost before the outside normalization is at most
\[
 \frac{\varphi^*(u)|C_u|}{4}\sqrt{H_q+B_q/m_u}\,
 \min\{\sqrt{H_r+B_r/m_u}\,J,\ J_2\}.
\]
Cauchy–Schwarz gives the first entry by retaining one large-prime norm. Bounding both identical smooth sums pointwise gives the second. In both entries the same character occurs on all three factors. The Round 2 explicit formula handles the omitted primes dividing \(Nu\), prime powers, trivial zeros, the integrated zero-count tail and the Mellin moments. Its Mellin majorant applies to this same \(W_b\). The spectral inputs depend on the fixed windows and \(b\). Their only remaining \(L\) dependence after normalization is \(6Le^{-L/2}/v\). [Spectral envelopes and primitive-projector derivation](CODEX_ROUND2.md) · [Normalization and common restriction check](REVIEW_of_CODEX_ROUND2.md)

All finite ordinary density polynomials and switched conductor weights are formed from rational prime factors. The logarithmic moments use outward-rounded Arb balls. For the switched tail, the empty, singleton and pair coefficients after multiplying by primitive multiplicities have absolute sizes \(1-e_1+e_2\), \((1-g_p)|1-e_1+g_p|\) and \((1-g_p)(1-g_r)\). Each head subset contributes \(V_H\). All-prime spectral budgets apply after deletions, **even for a switched prime above the ordinary cutoff**. If \(p\mid N\), the new coefficient is \(C'_u=C_u-C_{pu}\). Before conductor bins, write the norm factor including \(D_u\) as \(A(u)\). The diagonal and off-diagonal multiply, respectively, by
\[
 D_p=\frac{p-2}{p-1}\ge\frac1{p-1},\qquad
 \frac{D_p}{m_p}=\frac{2p-3}{p(p-1)}\ge\frac1{p-1}.
\]
Thus each of the two norms, carrying its own \(\sqrt{D_u}\), changes by a factor at least \(1/\sqrt{p-1}\). This includes a pointwise norm \(\sqrt{D_u}\) times its conductor-increasing envelope. Taking the minimum preserves the comparison. It follows that \(\varphi(p)A(pu)\ge A(u)\). The triangle inequality now bounds the new sum of \(\varphi(u)|C'_u|A(u)\) by the old absolute sum, with no volume discount needed. Conductor 1 is excluded from the character cost on both sides. Iterate and then round log conductors up and log effective spacings down. This stronger local inequality is why a single entirely folded polynomial can be used on each group.

## Why two endpoint checks prove a panel

The two ordinary witnesses in the table are optimized at \(a+f_0(b-a)\) and \(a+f_1(b-a)\). Rebase their progression coefficients to the left endpoint by outward rounding. After including the finite-square deviation, each certified ordinary loss has the form \(G_i+E_i e^{-(L-a)/2}\), plus the shared elementary tail. Here \(G_i,E_i\) are fixed directed integers divided by \(10^{24}\). For \(\theta=(L-a)/(b-a)\), their convex combination still bounds the same ordinary deficit. Its constant part is affine. Its exponential part has second derivative
\[
 e^{-(L-a)/2}\left[\frac{(1-\theta)E_0+\theta E_1}{4}
                  -\frac{E_1-E_0}{b-a}\right].
\]
The exact rational comparison \((b-a)\min(E_0,E_1)\ge4(E_1-E_0)\) passes on every panel. The ordinary loss is consequently convex. The principal tangent integral is convex by the preceding argument. The remaining terms are linear in \(L\) or nonnegative multiples of \(Le^{-L/2}\) and \(Le^{-2L}\), both convex here. The sum is bounded by the chord through its two endpoint values. Equivalently the margin on the **entire** panel is at least its smaller directed endpoint margin. All changes of sieve and normalization at a shared endpoint are legitimate existence bounds for that same \(N\).

## Independence, scope and reproduction

The earlier Round 2 proof covered \([58,60]\) with two intervals. P6 gave an upper half-line beginning at 827.473721. The present certificate uses neither a budget from the all-even archive nor its averaged Rosser comparison. It replaces Rosser polynomials on both sides, uses one common smooth rectangle per first-factor group, and couples the ordinary and principal costs at the same value of \(L\). It reuses the classical Chen half-weight, the explicit formula and primitive-projector ideas. The spectral envelope and prime-mass routines are our earlier local implementations of cited analytic estimates. The public bridge already uses small-head Bonferroni estimates. The claim of a different proof concerns the construction and the four-panel certificate. The all-even implication under GRH had already been claimed. [Round 2](CODEX_ROUND2.md) · [P6](CODEX_P6.md) · [Pinned public proof](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/tree/d5de7d8279fa276736c7413eae9557bd59670378)

Bordignon–Starichkova treat an explicit large threshold under GRH, Bordignon–Johnston–Starichkova the unconditional large-threshold problem, and Hubbard's 2026 note studies a different large-threshold retuning under its stated hypotheses. The sources checked do not establish priority for this interpolation. The previously verified binary Goldbach range through \(4\cdot10^{18}\) overlaps our first interval, and the driver checks \(e^{42.83}<4\cdot10^{18}\) directly. [GRH journal paper](https://doi.org/10.1007/s11139-024-00866-x) · [Unconditional paper](https://arxiv.org/abs/2207.09452) · [Hubbard v4](https://hexagonmath.org/2610.00560v4) · [Oliveira e Silva–Herzog–Pardi](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf)

Run from the target folder. The driver checks the zero-sum constants, an exact rational direct transform for degrees 1–5, the four-prime switched projection, the geometric side conditions, the curvature comparison, all eight endpoint margins and the closed joins. Endpoint columns are upper budgets and the final margins are lower bounds. Most arithmetic uses 288-bit Arb. Cumulative prime reciprocals and support counts additionally use directed integer arithmetic. A float in the inherited zero-count code only chooses among independently valid upper estimates. No optimization transcript is needed to reproduce the four fixed panels. No file from the public tree is opened or executed by these scripts. [python-flint 0.9.0 Arb reference](https://python-flint.readthedocs.io/en/stable/arb.html)

~~~sh
set -o pipefail
nice -n 10 ../../.venv/bin/python -B p9_certificate.py | tail -4
rg '  (CODEX_P9\.md|p9_[^ ]+\.py)$' SHA256SUMS_codex.txt | shasum -a 256 -c -
~~~

The local driver exited 0 with python-flint 0.9.0 and returned the numerator above. The launch used the requested `nice -n 10` prefix. macOS denied the priority change and the driver measured inherited niceness 5. Context7 reported its monthly quota, so the installed interval API was checked against the official 0.9.0 reference. There has been no external review or publication of this certificate.

The replay imports the existing local files below. Their SHA-256 values identify the arithmetic and spectral dependencies.

~~~
ea72014d4288b49c7d99411cfb493ead197af63962c5605ea51f288f302f9d12  p3_primes.py
52cc307654d724e9d5d4ac41316cdec8d718efb0ac4dd711e71fbeaf22b144d9  codex2_support.py
2fbb47069363ed3a18c92f3bd142b96e1171cbeb8e0f10ca38678a89c1ebba95  codex2_windows.py
d26db31538096775e343979e76ce85ef62309583e279e80a7f0ca7af1e230d17  codex_kernel.py
~~~
