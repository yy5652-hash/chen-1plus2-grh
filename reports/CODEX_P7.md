> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

PARTIAL — conditional on Dirichlet GRH.
One fixed parameter set certifies the prime-plus-prime-or-squarefree-semiprime conclusion for 312.8 ≤ log N ≤ 828, overlapping P6.
The requested interval 43 ≤ log N < 312.8 remains uncovered by this route. The original P6 scalar has a parameter-independent obstruction at its lower end.

## Certified cover

Write \(L=\log N\) and let \(C(N)\) count prime summands whose complement is prime or the product of two distinct primes. On the single closed interval \([312.8,828]\) we obtain \(C(N)/\Theta_7\ge K_7>0.00022042\), with \(\Theta_7=U_N N/(6L^2)\) and \(U_N\) as in P6. The overlap with the previously proved half-line starting at 827.473721 covers the rounding gap above the requested endpoint 827.47. The endpoint 312.8 is a certified choice. Optimality is open. [P6 derivation and starting threshold](CODEX_P6.md)

| Calculation | Certified interval | Strict lower bound at its left end |
|---|---|---:|
| Original P6 budgets, original 256 prime-exponent bands, retuned base and conductor cutoff | [827.4695, 828] | \(1.14\times10^{-7}\) |
| Same calculation with 8,192 internal prime-exponent bands | [827.313, 828] | \(2.02\times10^{-6}\) |
| Unweighted P6 prime sequence and rectangular switch, with improved modulus counting | [625, 828] | 0.00229 |
| Quadratic prime weight, variable ordinary sieve level, Mellin switch | **[312.8, 828]** | **0.00022042** |

Only the last row is needed for the cover. The rows above it quantify how much comes from each change. They overlap and use P6's normalization in the first three rows. All bands and smooth-number tables inside a row concern prime exponents or modulus sizes. The last row uses the following exact decimal parameters throughout its entire \(L\)-interval.

| \(a\) | \(b\) | \(t_1\) | \(t_m\) | \(t_3\) | \(\ell\) | \(\rho\) | \(g_-\) | \(g_+\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .09143 | .31642 | .48325 | .48222 | .45562 | 1.50 | .2263 | .0084 | .0137 |

Set \(z=N^a,\ y=N^b,\ c_0=1-2b,\ k=.99938,\ d_0=.507,\ U_0=.74130,\ v=.000004,\ \eta=.31\). For \(u=\log q/L\) the ordinary upper sieve has level \(N^{t(u)}/q\), where
\[
 h=t_m-3a,\qquad
 t(u)=t_m+g_-(h-u)_+ + g_+(u-h)_+ .
\]
The lower and switched levels are \(N^{t_1}\) and \(N^{t_3}\). The switched prime cutoff is \(y\), and the two conductor boundaries in a block are \(Y^\rho\) and \(N^\eta\).

| Contribution to \(K_7\), in units of \(\Theta_7\) | Directed bound at \(L=312.8\) |
|---|---:|
| Ordinary sieve main term \(O\) | \(>2.795209780\) |
| Switched principal term \(M\) | \(<2.710171334\) |
| Ordinary progression errors \(A\) | \(<0.064013839\) |
| Switched character errors \(S\) | \(<0.020803580\) |
| Elementary deductions \(E\) | \(<0.000000602\) |

The asserted margin uses the full Arb enclosures in \(K_7=O-M-A-S-E\). The ordinary progression fee is the largest remaining error. The proof of uniformity appears below.

## What parameter changes alone can do

For the first two rows keep P6's \(a,b,t_i,\ell,k,U_0,v\) and its moment cutoff 7. Set the moment base to the left endpoint, and take \(R_0=.2Y^{1/6}\). In the P6 switch budget the small-conductor term acquires a factor \(.2^2\), and the inverse-conductor term a factor \(1/.2\). The imprimitive deletion in the former still fits its coefficient 24 since \(1/(\log 2\sqrt Y R_0)<1\). Every summand still decreases above the base. The old 256-band evaluation at 827.47 gave \(K<-2.79\times10^{-6}\). [Direct P6 certificate](p7_native.py)

There is a quantitative obstruction even if the level-side checks are provisionally granted. For P6's printed domain \(4<t_i/a<6\) for \(i=1,2\), \(t_1<1/2\), \(t_2-b>a\), and \(.30<b<1/3\), we have \(.06<a<1/8\). Since \(f\le1\), the entire positive contribution is at most \(1/a<50/3\). At 43 the square deduction alone gives \(K(43)<-6.4348\).

More generally retain the two P6 conductor fees evaluated at the smallest allowed column \(y\), and allow an arbitrary positive split \(R\) at that endpoint. Their bracket contains \(24\ell L R^2/\sqrt y+2.2\sqrt{24\ell}/R\). Minimize in \(R\), use \(1-a-2b>5/24\), then minimize \(e^\ell/\ell^{1/3}\). The combined normalized charge is at least
\[
 \frac{5}{24U_0}\left(\frac{3e\,24^2(2.2)^2}{4}\right)^{1/3}
 L^{10/3}e^{-L/18}.
\]
This expression has a single maximum at 60. Its values at 43 and 320 both exceed \(50/3\), so these P6 budgets cannot certify **any point of [43,320]** by this retuning. Separately, the positive inverse-log terms of P6's \(q_+(L)\) alone exceed .182 up through 765.90. Its fixed ordinary progression allowance therefore also requires recalibration below there. These are obstructions to the indicated estimates. They do not give counterexamples to Chen representations. [Arb inequalities](p7_native.py) · [Bordignon–Starichkova, Lemma 3](https://arxiv.org/pdf/2211.08844#page=3)

## Ordinary sieve and the four small primes

Use \(w(x)=x(1-x)\) on \([0,1]\), extended by zero. Weight an ordinary summand \(n\) by \(\Lambda(n)w(n/N)/L\), deleting from the start bases dividing \(N\) or \(3\cdot5\cdot7\cdot13\). Its central mass is \(N/(6L)\). The P6 pointwise inequality applies to this nonnegative weight. A squarefree unwanted survivor of positive weight has exactly three factors since \(a+3b\ge1\). In its ordered switched count the distinguished prime \(q\) has multiplicity weight 1 on \([z,y)\) and \(2/3\) on \([y,N^{c_0}]\), with the other two primes \(r,s\ge y\). The outer factor is \(1/4\). For a prime summand the switched weight is at most \(w(qrs/N)\) since \(w(1-x)=w(x)\) and \(\log n\le L\). Proper prime powers can be removed once from the pointwise balance, at cost at most \(\sqrt N L/\log 2\). Adding the P6 square and endpoint costs gives
\[
 E=\frac{6L^2}{U_0}\left(2e^{-aL}+e^{-(1-b)L}+e^{-L}+
               \frac{L}{\log2}e^{-L/2}\right).
\]

We use the averaged Rosser labels and their \(V_N f,V_N F\) mass comparisons proved in P6, following the pinned manuscript. They are a shared analytic input. For either actual sieve cutoff \(x=z,y\), \(1-v<V_N(x)\log x/U_N<1+v\). The P6 prime computation gave \(C_*(1-10^{-9})>.74130815\), with finite positive support deficits confined to \(3,5,11\) and their sum \(<.507\). Decreasing \(k\) preserves that finite bound. Above \(10^7\) the certificate rechecks \((1-v)(1-E_r(10^7))(1-1/(10^7-2))>k\), where \(E_r(x)=3\log x/(8\pi\sqrt x)\). The product and reciprocal comparisons are checked at the new smallest \(z\). In particular \(\tau_p\ge k\log p\) for \(p>61\) and \(\tau_p\ge U_0/W(p)\) on the head, with \(W\) the all-odd-prime product from P6. [P6 support and mass lemmas](CODEX_P6.md) · [Pinned manuscript, §3](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf) · [Lee–Nosal, Corollary 1.3](https://arxiv.org/html/2312.05628v4#S1)

The quadratic Mellin kernel is \(N^s/((s+1)(s+2))\). Under Dirichlet GRH the ordinary absolute fee for a primitive character of conductor \(f\), before dividing by \(L\), is at most \((.26\log f+.51)\sqrt N\), including the common and imprimitive deletions. Here is the dependence on \(f\) beyond the range previously used in Round 2. On a nontrivial zero the reciprocal denominator is at most \(1/(1.93^2+\gamma^2)\). Use the real completed logarithmic derivative at \(2.43\) and divide by \(1.93\). The conductor coefficient is \(1/(2\cdot1.93)<.26\). For the constant use \(\psi(x)\le\log x\), the Euler-series bound \((2.43-1)^{-2}+1/(2.43e)\), and the pole terms for zeta, where \(\zeta'/\zeta<0\). This gives \(<.5\). Moving to \(\Re s=-1/2\) costs at most \((L+40)/\sqrt N\) on the left line, by the functional equation bound \(\log f+2\log(4+|t|)+20\) and the integrable majorant \(1/(t^2+1/4)\). A possible trivial zero costs \(1/2\). Deleted prime-power chains cost at most \((2L/\log2+4)L\), including primes dividing the inducing modulus. The certificate absorbs these last errors in \(.01\sqrt N\). [Round 2 contour derivation](CODEX_ROUND2.md) · [Dirichlet functional equation](https://dlmf.nist.gov/25.15) · [Digamma integral](https://dlmf.nist.gov/5.9)

For each realization of the sieve labels the supported sets are closed under deletion of a prime. In descending order, a newly tested prefix of length \(j\) after deletion has label sum and last label at most those of the old tested prefix of length \(j\). Fix all factors outside \(F_0=\{3,5,7,13\}\), including a possible medium prime. Let \(I_e\) indicate the supported extensions \(e\) inside \(F_0\), after dropping primes dividing \(N\). They too form a downward-closed family. Common deletion makes all extensions of the same character identical on the ordinary sequence. Before taking absolute values, collect the coefficients at each exact head conductor \(j\). With \(g_p=1/(p-1)\), their total absolute cost per outside character, after removing its common modulus denominator, is exactly
\[
 \sum_{j\mid\prod F_0}\prod_{p\mid j}(p-2)
 \left|\sum_{e:\ j\mid e}\mu(e)g(e)I_e\right|
 =\sum_e I_e\prod_{p\mid e}(1-2g_p).
\]
Indeed, after factoring out \(\mu(j)g(j)\), the inner signed sum is nonnegative. Each odd layer of degree \(2i+1\) has weight at most its preceding even layer times \(\sum_{p\in F_0}g_p/(2i+1)\), by counting its parents. The sum of the four \(g_p\) is exactly 1. Removing the absolute value and summing the divisors of \(e\) gives the identity. This accounts in particular for the zero coefficient on head sets containing 3. The principal character participates with its main term subtracted before folding. The identity holds before averaging over the labels. The check script also verifies it over all 168 downward-closed families on these four primes using exact fractions. [Verification](p7_checks.py)

## Counting the supported moduli

Write a modulus of the sieve weight as \(dc\) with \(c\) composed of the 17 odd primes through 61 and every prime of \(d\) larger than 61. If the sieve level is \(D\), put \(X=D^{1/k}\), or use any larger \(X\). For a fixed \(c\) compute a cap \(s_c\le1\) such that \(d\le Xs_c\) whenever \(d\) has at least two prime factors. The following finite rule specifies the cap.

* Start with tail slack \(k\log61\) if the last tail position is untested and \(2k\log61\) if it is tested. In the former case the preceding test paid for two copies of a label at least as large as the last tail label.
* For each parity, maximize this slack against the sum of all head labels and against the tested head prefix sums plus twice their last label. Use \(U_0/W(p)\) as each head label. Choose the smaller of the two parity maxima \(B_c\), and set \(s_c=e^{-B_c/k}\). All tail labels already pay \(k\log d\).
* Group by \(m=\lceil B_c/k\rceil\). The bucket mass is the sum of \(s_c\), multiplied in the ordinary folded count by the factors \(1-2g_p\) just proved. Without folding, \(\sum_cs_c<.100916\) and the largest bucket is 55. A tail of size zero or one is included automatically when \(Xs_c\) exceeds the largest possible single prime for every \(c\). Otherwise add \(2^{17}(1+Z)/X\), with \(Z\) the tail prime cutoff. In the switched upper weight a single tail prime is at most \(D^{1/(3k)}\) from its first test.

Here is the density bound used inside each bucket. Let \(P(Y)\) count squarefree \(61\)-rough integers up to \(Y\) with every prime at most \(Z\), including 1. Write \(T=\log Z\) and enclose \(T_-\le T\le T_+\) outwards. The table \(R_j\) bounds \(P(Y)/Y\) uniformly for \(Y\ge Z^{j/n}\), with \(n=160\) and \(R_j=1\) for \(j\le0\). The squarefree log identity gives
\[
 P(Y)\log Y\le \int_1^Y P(t)\frac{dt}{t}
       +\sum_{61<p\le Z}(\log p)P(Y/p).
\]
For the integral divided by \(Y\) use \(J_0=1,\ J_j=(1-\lambda)R_{j-1}+\lambda J_{j-1}\), where \(\lambda=e^{-T_-/n}\). This partitions at \(Y/Z^{i/n}\). Taking the larger geometric tail probability is safe because earlier table entries are larger. For the prime term, the upper-tail mass of \(\sum(\log p)/p\) above \(Z^u\) is at most
\[
 T\big(1-\max(u,\log61/T)\big)+\delta,\qquad
 \delta=.26+\frac{3T_-^2e^{-T_-/2}}{8\pi},\quad 0\le u\le1 .
\]
This follows from Lee–Nosal (4) at both ends and the maximum of \(3x^2 e^{-x/2}/(8\pi)\) at \(x=4\). The cofactor bound increases with \(u\), so the discrepancy is charged once at 1. The missing initial interval saves at least \((\log61)R_{j-1}\) before division by \(T\). Thus, for \(s=j/n\), one candidate bound is
\[
 \frac{1}{s}\left[\frac1n\sum_{i=1}^n R_{j-i}
       +\max(C/T_-,C/T_+)\right],\qquad
 C=J_j+\delta R_{j-n}-(\log61)R_{j-1}.
\]
Take the minimum with \(R_{j-1}\) and elementary rough-count bounds. For each initial subset of \(d\) primes starting with 2, inclusion-exclusion gives volume times \(Y\) plus \(2^{d-1}\). An integer sieve up to two million also verifies density at most .159 from 67 and .153 from 1,000. Below 67 only 1 survives. Above two million the primes through 43 give the .153 bound directly. Each bucket uses table index rounded down from \(n(\log X/\log Z-m/T_-)\), clipped to the certified table range. [Density and cap certificate](p7_support.py) · [Lee–Nosal (4)](https://arxiv.org/html/2312.05628v4#S1)

The table bounds are stored as outward upper endpoints and explicitly capped by their predecessors to preserve monotonicity. For the lower sieve take \(X=N^{t_1/k}\) and \(Z=z\). For an ordinary upper band \([u,w]\subset[a,b]\), let \(t=\max(t(u),t(w))\), which bounds the level exponent across the band by convexity. Use \(X=N^{t/k}/q\), which dominates \((N^t/q)^{1/k}\). The largest-prime test permits \(Z=N^\alpha\), \(\alpha=\min(a,(t-u)/(3k))\). Moreover at most two tail primes exceed \(N^\beta,\ \beta=(t-u)/(5k)\), by the test at position three. If \(\beta<\alpha\), also count zero, one, or two such primes, with a \(1/2!\) for the ordered pair. The remaining tail is \(N^\beta\)-smooth. Partition \([\beta,\alpha]\) into 12 equal bands, charging reciprocal mass \(\log(w'/u')\) to the upper endpoint of each and a single extra \(2E_r(N_0^\beta)\) at the last endpoint, \(N_0=e^{312.8}\) in the main row. This dominates every nondecreasing cofactor-density bound by partial summation, and hence also its two-variable product integral by iteration. For an exponent tuple with sum \(v'\), use \(\log(X/P)/L\ge t/k-w-v'\) in the bucket bound. Take the smaller of these two independently valid counts. All internal tables have fixed arithmetic error directions.

For clarity, if \(D_1,D_i\) denote the resulting lower and upper-band density bounds, the ordinary error is
\[
 A=\frac{6L^2}{U_0}\left[D_1 f_1 H(t_1)
 +\tfrac12\sum_iD_i\big(\log(w_i/u_i)+E_r(N_0^{u_i})+E_r(N_0^{w_i})\big) f_i H(t_i)\right],
\]
where \(H(t)=e^{(t/k-1/2)L}\), and \(f_i=.26(t_i/k+d_0/(kL))+.51/L\) with the corresponding lower-branch definition. The \(d_0\) enters the GRH fee through the full modulus bound. The head caps already paid for it in the counts. The main row uses 1,024 equal ordinary prime-exponent bands.

## Sieve masses and the exact hyperbola

For the ordinary lower main term use P6's \(M_0\). In the subtracted upper integral \(\int_a^b F((t(u)-u)/a)\,du/(2au)\), split at \(h\), where the argument is 3. Put \(P=t(a)\), \(Q=t(b)\), \(H=P/a-4\), and \(G=e^\gamma\). The integral equals
\[
 \frac{G}{t_m+g_-h}\left[\log\frac{(P-a)h}{3a^2}+I\right]
 +\frac{G}{t_m-g_+h}\log\frac{3ab}{(Q-b)h},
\quad
 I=\int_0^H\frac{\log(1+x)}{2+x}
   \left[\log\frac{3+H}{3+x}+\log\!\left(1+\frac{H-x}{1+g_-}\right)\right]dx .
\]
This follows by changing to \(r=(t(u)-u)/a\) on both affine segments, using the P6 delay formula for \(rF(r)\). The prime-sum error adds \(2vG/(Q-b)\), then the \(1/(q-1)\) replacement divides by \(1-v\). Subtract from \(M_0\) and multiply the positive difference by \(1-v\) to obtain \(O\). The 2,048-panel Simpson remainder is the P6 bound \(6200H^5/(180\cdot2048^4)\), since \(1+g_-\ge1\). A separate complex-ball quadrature in the original \(r,u\) variables checks the result. [Implementation](p7_cover.py) · [Independent integral check](p7_checks.py)

For the switched principal term keep \(w(qrs/N)\) on the exact hyperbola and put \(x=N/(qr)\), \(T=\log x\ge bL\). The prime sum over \(s\le x\) is at most
\[
 \frac{x}{6T}\left(1+\frac{5}{6T}+\frac{19}{9T^2}+\frac{.01}{L}\right).
\]
The contribution below \(\sqrt x\) is at most \(\sqrt x\). On the rest integrate \(w(s/x)\) against \(d\operatorname{li}(s)\). Schoenfeld and partial summation give total discarded/error cost at most \(\sqrt x(1+T)\), absorbed in the last allowance. With \(v'=s/x,\ d=-\log v'\le T/2\), use \(T/(T-d)\le1+d/T+2d^2/T^2\). The three full integrals of \(w(v')\{1,d,d^2\}\) are \(1/6,5/36,19/108\). [Schoenfeld bound as stated in Bordignon–Starichkova, Lemma 1](https://arxiv.org/pdf/2211.08844#page=2)

Use the P6 60-term upper sum \(c^+\) for the two triple integrals. Only the distinguished \(q\) can be a sieve prime dividing \(qrs\). For each triple, the coprime character center therefore sees the original upper mass comparison with at most that one prime removed, costing a factor at most \(1+1/(z-2)\). Deletion leaves all coefficients on the surviving subsets unchanged. This incorporates the coprime center directly in the principal term. The resulting bound is
\[
 M=\frac{G}{t_3}(1+v)(1+1/(z-2))
 \left(1+\frac{5/(6b)+19/(9b^2L)+.01}{L}\right)
 \left[c^++3v+4v\big(\log(c_0/a)+2v\big)\right].
\]
The two reciprocal-prime discrepancies are those in P6 with no enlargement of the hyperbola. [P6 principal integral](CODEX_P6.md)

## The switched character bound

For the errors only, split \(n=qr\) into \([V_0,X)\), where \(X=e^\ell V_0,\ Y=N/V_0,\ W=XY=e^\ell N\), starting at \(V_0=zy\). Use the full last block and primes \(y\le s\le Y\). There are at most \(B_L=1+(1-a-2b)L/\ell\) blocks. The exact weight \(w(ns/N)\) vanishes when \(ns>N\). Thus the wide block incurs no \(e^\ell\) overcharge on \(M\).

Divide the coefficients of \(n\) by \(4/3\) for the moment and write \(d_\ell=1-e^{-\ell}\). For a fixed \(q\), Schoenfeld bounds the number of \(r\) in \([Xe^{-\ell}/q,X/q)\) by \(C d_\ell X/(qL)\), where
\[
 C=(b-\ell/L)^{-1}+\frac{L^2e^{-bL/2}}{4\pi d_\ell}+\frac{2Le^{-bL}}{d_\ell}.
\]
If \(q<y\), it is unique and its normalized weight is \(3/4\). For \(q\ge y\), each available order weighs \(1/2\) and there are at most two. In the squared norm the small-\(q\) weight is \(9/16\) and in the large-\(q\) range the square is at most the weight. Summing \(1/q\) on the two bands gives first-column one-norm \(\le3.6 d_\ell X/L\) and squared two-norm \(\le2.7 d_\ell X/L\). The prime column has squared norm \(\le3.3Y/L\).

For a squarefree sieve modulus, remove the coprime principal character and write the primitive conductor as \(r_0>1\). The remaining modulus factor \(m\) restricts both columns to integers coprime to \(m\). For \(H_3=e^{(t_3L+d_0)/k}\),
\[
 \sum_{m\le H_3,\ m\ {\rm odd}}\frac{\mu^2(m)}{\varphi(m)}
 \le\tfrac12\sum_{m\le2H_3}\frac{\mu^2(m)}{\varphi(m)}<.26L .
\]
Each odd \(m\le H_3\) occurs with the same weight at \(m,2m\) in the full sum. The last estimate uses the explicit logarithmic bound of BS Lemma 5. [Bordignon–Starichkova, Lemma 5](https://arxiv.org/pdf/2211.08844#page=3)

For \(r_0\le Y^\rho\), Lee's character bound gives \(|\vartheta(x,\chi)|\le .065 L\sqrt{x}\log x\) for \(y\le x\le Y\). Use Table 5 at \(\log x_0=80\) for \(r_0\le e^{80}\), and 150 otherwise. The script checks both \(r_0\le x_0\le y\) conditions over the closed interval, using its actual upper endpoint 828. Partial summation on any prime prefix from \(y\) gives coefficient at most \(.065(2+2/(bL))\) times \(L\sqrt Y\). Endpoint and imprimitive deletions add less than \(.001L\sqrt Y\). For fixed \(n\), insertion of \(w(ns/N)\) costs a multiplier at most one by its sup norm and total variation. Thus \(.14L\sqrt Y\) suffices. The number of primitive characters at \(r_0\) cancels the denominator \(\varphi(r_0)\) in this upper bound. Summing \(m,r_0\), then using the one-norm of the other column, costs at most \(.14d_\ell L W Y^{-(1/2-\rho)}\) per block. [Lee, Corollary 4.4 and Table 5](https://arxiv.org/pdf/2301.13457#page=16)

For larger conductors use the absolutely convergent inverse Mellin formula for \(w(v)\) on \(\Re s=0\). Its kernel \(1/((1+s)(2+s))\) has line norm at most \(1/(2\sqrt2)<.354\) by Cauchy–Schwarz. Each frequency twists both columns by unit-modulus coefficients. For conductor \(u<r\le v_1\), Abel summation with the sharp multiplicative large sieve bounds the primitive bilinear sum with its \(1/\varphi(r)\) weights by the product of the column norms times
\[
 2v_1+(1+\log(v_1/u))(\sqrt X+\sqrt Y)+\sqrt W/u.
\]
Indeed the cumulative bound with \(r/\varphi(r)\) is at most the norm product times \(\sqrt{(X+t^2)(Y+t^2)}\le t^2+t(\sqrt X+\sqrt Y)+\sqrt W\). Partial summation with \(1/t\) gives the display. Cauchy–Schwarz allows restrictions on the moduli and coefficients of absolute value at most one. [Multiplicative large sieve, Kedlaya, Theorem 16.2](https://kskedlaya.org/ant/chap-largesieve2.html)

On \(Y^\rho<r_0\le Q=N^\eta\), take \(v_1\le Q\) and pay \(.26L\) for the \(m\)-sum. On \(r_0>Q\), write the full modulus as \(c d\) with head \(c\mid\prod_{3\le p\le61}p\) and tail \(d=rm\). Average over the characters modulo \(c\), treating each as a twist of both columns. If its primitive conductor is \(j\mid c\), then \(rj>Q\) implies \(r>Q/c\). The head-cap bound gives \(r\le s_c N^{t_3/k}/m\). For the \(2v_1\) term the tail \(m\)-sum now costs at most
\(\prod_{p>61}(1+1/(p(p-1)))\le e^{1/61}\).
For the mixed and inverse terms it costs at most \(.26L\) per head. In the high range \(Q/c>1\), and all upper endpoints are below \(\sqrt N\). Summing \(c\) uses \(D_h=2^{17}\), \(F_h=\prod_{3\le p\le61,\ p\ \mathrm{prime}}(1+p)\), and \(J_h=\sum_c s_c\). Each larger-conductor contribution pays the Mellin line norm only once.

For reproduction let \(g(s)=e^{-bsL}/(1-e^{-\ell s})\), the bound for \(\sum_{\rm blocks}Y^{-s}\), and retain \(H(t)=e^{(t/k-1/2)L}\). In units of \(\Theta_7\), restoration of \(4/3\) and the quarter subtraction give
\[
\begin{aligned}
 S={2L^2e^\ell\over U_0}\Big\{&
 .14d_\ell L\,g(1/2-\rho)
 +{.354\sqrt{2.7\cdot3.3 d_\ell}\over L}
 \big[B_L(T_0+T_1)+.26L\{g(\rho)+B_L F_h e^{-\eta L}\}\big]\Big\},\\
 T_0={}& e^{-\ell/2}\big[.52L e^{-(1/2-\eta)L}
                      +2e^{1/61}J_h H(t_3)\big],\\
 T_1={}&.53L^2(1+D_h)e^{-bL/2}.
\end{aligned}
\]
For \(T_1\) use \(X,Y\ge y\), \(1+\log(v_1/u)\le L\) and the bound on the odd \(m\)-sum. Taking one \(c\)-sum here permits the average over all its head characters. All factors in these charges are nonnegative.

## Closed-interval verification and provenance

Freeze all support bounds at the base endpoint, enclosing every auxiliary \(T=\log Z\) up to its value at 828. The reciprocal-sum allowances also decrease above the base. \(O\) is fixed, \(M\) decreases, and each elementary cost decreases. For \(A\), each \(L^2H(t)\) decreases since \((1/2-t/k)L>2\) at the base, even at the largest level on the band. The fees decrease as well. After expanding \(B_L\) in \(S\), all resulting terms are positive multiples of \(L^j e^{-\delta L}\), and the code verifies \(\delta L>j\) at the base. The auxiliary prime-count comparisons are worst at their indicated lower endpoint, apart from the upper bound for Lee's conductor range, which is checked at 828. This proves the stated lower bound on the whole closed interval with **one** parameter set.

For the comparison at 625, keep P6's unweighted primes, geometric rectangle enlargement and \(Y^{1/6}\) split. Use
\((a,b,t_1,t_2,t_3,\ell)=(.091257,.311557,.479213,.478607,.462377,.001813)\).
Recalibrate the ordinary coefficient to \(q_+(625)+(1/\log2+1/625)e^{-625/2}\), and the normalized prime-count factor to \(1+2.45/L\). Insert the modulus bounds above **without** the head-character discount. This yields the middle comparison row from the original type of inequality. [Unweighted certificate](p7_unweighted.py)

The independent computations here use no public middle-range cells, constants read from their outputs, or public executable code. The pinned proof already uses signed primitive-character accounting and complementary smoothing. P7 reuses its averaged sieve comparison through P6 and our earlier Round 2 quadratic kernel. The explicit four-prime norm identity, cap-weighted smooth-count recursion, level with a knot at sieve argument 3, and head/tail Mellin estimate above specify the differences. The result is a new certificate for this project and has not received an external proof review. An all-even independent proof and literature-wide priority remain unestablished. Relevant comparisons include the two-author GRH explicit sieve, the three-author unconditional sieve, and Hubbard's 2026 threshold calculation with its stated analytic inputs. [Pinned project scope](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/README.md) · [Bordignon–Starichkova](https://arxiv.org/abs/2211.08844) · [Bordignon–Johnston–Starichkova](https://arxiv.org/abs/2207.09452) · [Hubbard](https://hexagonmath.org/pdf/2610.00560v4)

Run locally in this folder with python-flint 0.9.0. The support exceptions use the unchanged P6 prime-product checker. P7 sign decisions use 176-bit Arb balls, exact integers or exact fractions. Only the optional candidate search ranks midpoints. The local system declined the requested niceness change and completed the checks at its permitted priority. Context7 returned its monthly quota limit. We checked the version-specific Arb interface against the tagged source. [python-flint 0.9.0](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

~~~sh
set -o pipefail
nice -n 10 ../../.venv/bin/python -B p6_support.py | head -4
nice -n 10 ../../.venv/bin/python -B p7_native.py | tail -7
nice -n 10 ../../.venv/bin/python -B p7_support.py | head -4
nice -n 10 ../../.venv/bin/python -B p7_unweighted.py | tail -1
nice -n 10 ../../.venv/bin/python -B p7_cover.py | tail -3
nice -n 10 ../../.venv/bin/python -B p7_checks.py | head -3
rg '  (CODEX_P7\.md|p7_[a-z_]+\.py)$' SHA256SUMS_codex.txt | shasum -a 256 -c
~~~
