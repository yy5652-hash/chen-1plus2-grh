> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

FULL PROOF DRAFT
Under Dirichlet GRH, 110 new closed intervals cover 120 ≤ log N ≤ 475. They join the earlier finite and large-number proofs and give the squarefree Chen conclusion for every even N ≥ 4.
Removing GRH remains open. The assembled proof awaits independent end-to-end review and Lean verification.

# An independent conditional proof of the squarefree Chen conclusion

**Theorem.** Assume the Riemann hypothesis for the zeta function and the generalized Riemann hypothesis for all primitive Dirichlet L-functions. Each even integer \(N\ge4\) can be written as \(p+r\) or \(p+rs\), with primes \(p,r,s\) and \(r\ne s\) in the second alternative. All logarithms are natural.

| Range | Argument used in this draft |
|---|---|
| \(4\le N\le4\cdot10^{18}\) | Published binary Goldbach verification. Its endpoint exceeds \(e^{42.83}\). [Oliveira e Silva, Herzog and Pardi](https://sweet.ua.pt/tos/bib/4.12.html) |
| \(42.83\le L=\log N\le120\) | 102 directed certificates, independently replayed by the Round 3 referee. Both requested clarifications are supplied below. [Round 3](CODEX_ROUND3.md) · [Referee report](REVIEW_of_CODEX_ROUND3.md) |
| \(120\le L\le475\) | The grouped Buchstab bounds and the Selberg square proved here. |
| \(475\le L<\infty\) | P8's single half-line with its \(j=6\) character estimate. Its proof gives increasing \(L K_6(L)\) on this range. The head certificate and the scalar endpoint were replayed for this draft. [P8, §§1–6 and the one-piece option](CODEX_P8.md) |

These are closed joins at 120 and 475. The last row uses P8's deterministic integer-modulus weights, smooth-modulus count, boundary correction and cited analytic inputs. The stronger P8 endpoint 468.438103 and the parallel P7 bridge are unnecessary. The finite and large-number proofs together constitute a draft independent of the public 2,020-cell computation. The public project already states the all-even conditional conclusion. [Prior manuscript and archive](https://zenodo.org/records/24603388)

## Reduction on a closed interval

Fix \([a,b]\subset[120,475]\). Set \(z=e^Z, y=e^Y, X=N/6\), \(g_p=1/(p-1)\) for odd primes, \(V(s)=\prod_{2<p\le s}(1-g_p)\), \(V_N(s)=\prod_{2<p\le s,\ p\nmid N}(1-g_p)\), and \(v=V(z)\). Take the ordinary mass \(\Lambda(t)(t/N)(1-t/N)\) for \(1\le t<N\), deleting chains with \((t,N\prod_{3\le p\le47}p)>1\) as in Round 3. Sift \(m=N-t\) at \(z\). From a survivor subtract half a unit per distinct prime \(z<q\le y\) dividing \(m\), and a unit per prime square dividing it. On every certified panel \(3Y>b\) and \(Z+3Y>b\). Thus a squarefree false positive can only be \(m=qrs\) with one medium prime and two larger distinct primes. Its coefficient is \(1/2\). Four or more prime factors force at least two medium factors. Removing prime powers \(t\) and \(m=1\) leaves a positive contribution only to the theorem. A positive lower bound in units \(XV_N(z)\) suffices.

### Ordinary sieve with a whole bin of primes in one update

Use the common-deletion head lemma of Round 3. For the lower root \(Q=1\) put \(n=H=1\). For an upper bin of medium primes take its full count \(n\) and \(H=\sum_Q1/(Q-1)\), skipping empty bins. A prefix \(w\) of previously selected larger primes has outside mass \(h=H/\varphi(w)\). Center each ordinary progression sum at \(XV_N(s)\sum_{(Q,N)=1}1/\varphi(Qw)\) after sifting through \(s\). The upward and downward losses here have units \(XhV_N(z)/v\). For either sign an integer state \(k\) certifies both \(\log(Qw)\le k/8\) and \(n/h\le e^{k/8}\). A bin with \((j-1)/8<\log Q\le j/8\) starts at \(k=j\). Indeed \(1/(Q-1)\ge e^{-j/8}\); adjoining a prime multiplies the two quantities being bounded by \(p\) and \(p-1\), respectively, at cost \(\lceil8\log p\rceil\).

For clarity, the initial head bound in these units is the least over the admissible Round 3 head rules of the one-sided gap \(|s_0-V(47)|\) plus
\[
 6e^{-a/2}\left[e^K\{(\max(0,.254602K-.09378)+10^5e^{-a/2})A+.254602B/8\}
                       +(7/12)A\right],\qquad K=k/8.
\]
Here \(s_0\) is the signed head model, \(A=\sum_u P_u|C_u|\), \(B=\sum_u P_u|C_u|\lceil8\log u\rceil\), \(P_u=\prod_{p\mid u}(p-2)\), and \(C_u=\sum_{u\mid d}\lambda_d/\varphi(d)\) on the head. The old head gap stored at log cutoff 4 is multiplied back by \(V(e^4)\). The separate \(7/12\) fee has outside mass at most \(h\) for the globally principal character. The nonpole fee has outside multiplicity at most \(n\). For the enlarged domain \(K\le a/2+4\le244\), the head costs at most 24 more. The shifted-line bound of Round 3 with \(\log f\le268\) costs less than \(300N^{-1/2}<1\); the possible trivial zero costs at most \(1/2\). Fewer than \(1+480/\log3+14+1+244/\log47<517\) prime chains are deleted, each at cost at most \(480/4\). These bounds justify the displayed \(10^5\) uniformly. [Head and deletion proof](CODEX_ROUND3.md) · [Zero sum under GRH](CODEX_ROUND1.md)

Process primes from 53 to \(e^{11/2}\) individually as in Round 3. For a subsequent bin of tick \(j\), write \(H_j\ge\sum g_p\), \(V_-\ge V(e^{(j-1)/8})\), \(V_+\ge V(e^{j/8})\), and \(m_n=H_j^n/n!\). Let \(U,D\) be the incoming loss bounds. For any strictly decreasing \(n\)-tuple chosen within this bin, the weights are products of its \(g_p\)'s, with total at most \(m_n\), by expansion of the power. This remains true after any deletions. At depth \(n\ge1\), all previous bins have already been sifted, so the total downward cost is at most \(m_n V_-\) by nonnegativity. This follows from \(vV_N(s)/V_N(z)\le V(s)\) for \(s\le z\).

Unroll the Buchstab subtraction, which interchanges the upward and downward child costs. Bound the sums of contributions at depth \(n\) by the following backward induction. At depth 6 take \(U_6(k)=m_6 U(k)+m_7 V_-\), \(D_6(k)=m_6V_-\). For \(n=5,\ldots,0\) take
\[
 U_n(k)=m_n U(k)+D_{n+1}(k+j),\qquad
 D_n(k)=\min\{C_n,\ m_n D(k)+U_{n+1}(k+j)\},
\]
where \(C_0=V_+\), \(C_n=m_nV_-\) for \(n>0\). For a missing child state use \(m_{n+1}V_-\) for its downward loss, and revert to the whole parent cap \(C_n\) when its upward loss would be needed. At depth zero this bounds the entire bin. Indeed the first terms bound stopping before another member of the bin is selected, and the second terms bound all extended decreasing tuples; the depth-six upward estimate uses only the unconditional depth-seven downward cap. This avoids enumerating the primes of large log size. All divisions and nonnegative products are rounded upwards on the \(10^{-62}\) grid.

**Round 3 referee corrections.** For \(p\mid N\) the child and its model vanish. The written upper update is at least the old upper loss. Since the upward child fee is nonnegative, the written lower update is at least \(\min(D_{\rm old},R_{\rm new})\), the valid smaller of the old loss and the new nonnegativity cap. The out-of-range rule can use the new cap directly. In the grouped argument the ineligible extensions likewise have zero contribution. On test provenance, the shipped Round 3 comparison imports production routines and checks upper capacities **40, 64, 89**. The 282 comparisons, both parities for capacities 0 through 140 on odd primes through 53, were a separate exact enumeration reproduced by the referee. Lower roots below the admissibility threshold there test algebraic identities only. [Round 3 checks](codex3_checks.py) · [Independent replay](REVIEW_of_CODEX_ROUND3.md)

For bin masses, exact prime reciprocals suffice through log 8. Through \(165/8\) reuse the local segmented prime counts of Round 2 on log steps \(1/1024\). If the floored left endpoint is \(m_0\), \(1/m_0\) bounds \(1/(p-1)\) above. Multiplying that bound by \(e^{-1/1024}(1-e^{-l})\) gives a lower bound for a fine-bin prime in a coarse bin starting at \(l\). Above \(165/8\) use the two RH reciprocal-sum bounds of Round 2 for the upper and lower deviations from \(\log(r/l)\), and the factor \((1-e^{-l})^{-1}\) on the upper bound for \(1/(p-1)\). Product bounds for \(V\) follow from \(-g/(1-g_{\max})\le\log(1-g)\le-g\). For square roots above \(z\), Stieltjes summation against \(e^{-u}\) gives
\[
 \sum_{p>z}p^{-2}\le e^{-Z}(1/Z+2\epsilon(Z)),\qquad
 \epsilon(u)=3u e^{-u/2}/25 .
\]
The continuous integral costs at most \(e^{-Z}/Z\); its endpoint and its integrated discrepancy each cost at most \(e^{-Z}\epsilon(Z)\). The quadratic sampling lemma for the cofactor coprime to 6 then gives the ordinary lower budget
\[
 O=1-D_0^{\rm root}/v-\tfrac12\sum_{8Z<j\le8Y}H_j(1+U^{\rm root}(j)/v)
       -\frac b{3v}e^{-Z}(1/Z+2\epsilon(Z))-\frac{9a}{2v}e^{-a/2}.
\]
The last term covers sampling, proper powers and the unit complement. [RH bounds, Theorem 1.2 and Corollary 1.3](https://arxiv.org/html/2312.05628) · [Sampling lemma](CODEX_ROUND1.md)

## Selberg's square on the switched sequence

In a band \(l<\log q\le r\) of the one-medium family, both other primes exceed \(y\). Give the ordered pair coefficient \(1/4\). Smooth **both** large-prime windows by the identical trapezoid with plateau \([Y,b-l-Y+.01]\), lower width .01 and upper width .8. Keep all three primes coprime to \(N\), also on the ramps. This dominates every genuine endpoint. Use the nonnegative weight
\[
 W_b(x)=x(1-x)\Big(1-\sum_{j=1}^4 x^j/(bj)\Big),\qquad 0\le x\le1,
\]
extended by zero, for \(x=qrs/N\). It majorizes \(x(1-x)\log(N(1-x))/L\) at the required endpoints. If the genuine prime \(N-qrs\le R\), charge it before sieving: its original sorted factorization is unique and its ordinary weight is at most \(bR/N\). Thus the full normalized endpoint fee per band is at most \(6bR^2e^{-2a}/v\).

For the other endpoints use the optimal Selberg square \((\sum_{d\mid N-qrs}\rho_d)^2\), with \(\rho_1=1\) and support odd, squarefree \(d\le R\) coprime to \(N\). Every log radius in the certificate is less than \(Y-.01\). Set \(h_p=1/(p-2)\), extend multiplicatively to squarefree integers, and let \(G_N(R)=\sum h(d)\) on this support. Write \(G_{Nd}\) for the additional exclusion of primes of \(d\). The minimizing weights and their model expectation for independent local events of probability \(g_p\) are
\[
 \rho_d=\mu(d)\frac{h(d)}{g(d)}\frac{G_{Nd}(R/d)}{G_N(R)},\qquad
 \mathbb E\Big(\sum_{d\mid m}\rho_d\Big)^2=1/G_N(R).
\]
In particular \(|\rho_d|\le1\), since \(\prod_{p\mid d}(1+h_p)G_{Nd}(R/d)\le G_N(R)\) by adjoining divisors of \(d\). The principal orthogonality term for a particular triple at modulus \(m=[i,j]\) is \(\mathbf1_{(m,Nqrs)=1}/\varphi(m)\). Neither large prime divides the support. If \(q\le R\), conditioning the positive square on absence of its \(q\)-event increases its expectation by a factor at most \((1-g_q)^{-1}\). This step permits dropping coprimality in the remaining positive principal integral. [Selberg quadratic form and minimizer](https://kskedlaya.org/ant/chap-selberg.html)

### Explicit denominator and first absolute moment

Let \(G\) omit only the prime 2 and put \(\Delta_x=\prod_{2<p\le x,\ p\mid N}(1-g_p)^{-1}\). Dropping the size restriction on the part supported on primes of \(N\) gives \(G\le\Delta_R G_N\). Also \(V_N(z)=v\Delta_z\) and \(\Delta_R/\Delta_z\le T=\exp[b/(Z(z-2))]\) by the log budget of \(N\).

Here are two explicit lower bounds on \(G(R)\). Put \(u=\log R,\ \beta_p=1/[p(p-2)]\). For an odd prime the exact local identity
\[
 1+h_p X=(1-X/p)^{-1}(1+2\beta_pX-\beta_pX^2)
\]
writes \(G(R)=\sum_d c_d H_o(R/d)\), where \(H_o(x)=\sum_{n\le x,\ n\ {\rm odd}}1/n\). The signed coefficients have \(\sum c_d=A=\prod(1+\beta_p)\) and \(\sum c_d\log d=0\); the first log moments of the two nonconstant terms cancel prime by prime. Absolute convergence with a quarter moment follows from
\[
 E=\prod_{p>2}(1+2\beta_p p^{1/4}+\beta_p p^{1/2})<\infty.
\]
For all \(x>0\), \(|H_o(x)-(\log x+\gamma+\log2)/2|\le2x^{-1/4}\). For \(x\ge1\) the left and right offsets on \([2k-1,2k+1)\) bracket their common limit; their difference is \(\tfrac12\log((2k+1)/(2k-1))\le2/x\). For \(x<1\) use \(x^{1/4}|\log x|\le4/e\). Consequently
\[
 G(R)\ge \tfrac A2(u+\gamma+\log2)-2Ee^{-u/4}.
\]
The code bounds \(A\) below through 3000 and \(E\) above by the same partial product times \(\exp[1.001(4/(3\cdot2999^{3/4})+2999^{-1/2})]\). This follows by summing each decreasing power over the larger set of odd integers.

For the second bound the cumulative coefficients of \(1+h_pX\) dominate those of \((1+\beta_pX)/(1-X/p)\) at every exponent. Above a finite cutoff use zero numerator coefficient instead of \(\beta_p\). Convolution with positive factors preserves cumulative domination. With \(A_0=\prod_{2<p\le3000}(1+\beta_p)\) and \(M=\sum_{2<p\le3000}\log p/(p-1)^2\), the bonus divisors under their normalized weights have mean log \(M\). On \(x\ge1\), \(H_o(x)\ge\tfrac12\log x+c\), \(c=1-\tfrac12\log3\), by comparing consecutive odd steps. The log term alone extends below 1. Markov's inequality bounds the bonus mass with divisor above \(R\) by \(M/u\). Thus \(G(R)\ge A_0(u-M)(1+2c/u)/2\). The certificate takes the larger of the two bounds, denoted by \(G_*\).

A second saving comes from summing the actual absolute weights. Expanding the minimizer and putting \(n=de\) gives the exact identity
\[
 \sum_d|\rho_d|=G_N(R)^{-1}\sum_n n h(n).
\]
Indeed \(\sum_{d\mid n}1/g(d)=n\) on its squarefree support. Let \(P\) be the part of \(3\cdot5\cdot7\cdot11\cdot13\) dividing \(N\) and \(\delta_P=\varphi(P)/P\). Enlarge the numerator sum to odd integers coprime to \(P\), with weight \(\prod_{p\mid n}(1+2/(p-2))\). Expand over divisors \(e\). By inclusion-exclusion the number of odd multiples of \(e\) coprime to \(P\), for \((e,P)=1\), is at most \(\delta_P R/(2e)+16\). Each odd counting function differs from half its argument by at most \(1/2\) and there are at most 32 terms. Sum the error using \(1\le\sqrt{R/e}\) for \(e\le R\). The resulting bound for the numerator is \(\delta_P B\), where
\[
 B=R\left(\tfrac12\prod_{p>2}(1+2/[p(p-2)])
 +\frac{16}{\delta_{\rm all}\sqrt R}\prod_{p>2}(1+2/[(p-2)\sqrt p])\right)
\]
and \(\delta_{\rm all}=\prod_{3\le p\le13}(1-1/p)\) over primes. The tails above 997 are bounded by \(\exp(1/997)\) and \(\exp(2\cdot997/(995\sqrt{997}))\), respectively, by telescoping or odd-integer integration.

After multiplication by \(v/V_N(z)\), the squared first moment is therefore at most
\[
 S_2=\min\{((R+1)/2)^2,\ (B/G_*)^2 D_{17}T\}.
\]
In fact \(\Delta_R^2/\Delta_z\le\Delta_R T\), and \((1-1/p)^2/(1-g_p)\le1\) cancels each small divisor in \(P\). For the remaining \(\Delta_R\) use \(D_{17}=\prod(p-1)/(p-2)\) over the longest initial prime segment starting at 17 for which twice the prime product is at most \(e^b\). Taking the smallest primes maximizes the charge at fixed count and minimizes its log cost. This controls every even \(N\) in the interval.

### Principal and character bounds on the same band

Write \(t_0=Y-.01\), \(d\mu(v)=\sum_p p^{-1}\delta_{\log p}(dv)\) and \(F_b(t)=e^{-t}W_b(e^{-t})\) for \(t\ge0\), zero otherwise. The principal weight divided by \(N\) is \(F_b(L-\log(qrs))/(qrs)\). Replace the two large-prime trapezoids by the full half-lines starting at \(t_0\) in this positive majorant. For \(s=L-\log q\), replacing the two measures by \(dv/v\) gives
\[
 I(s)=\int_0^\infty F_b(t)K(s-t)\,dt,\qquad
 K(w)=2\log(w/t_0-1)/w\quad(w\ge2t_0),
\]
with \(K=0\) below support. With \(D_F=(4/27)(2+25/(12b))\), the same two Stieltjes replacements as in Round 2 cost in total at most \(2D_F\epsilon(t_0)[\log((s-t_0)/t_0)+\epsilon(t_0)]\) for \(s>2t_0\). Each replacement uses the variation of the translated, restricted function extended by zero. The whole bound is zero for \(s\le2t_0\).

On \(2t_0\le w\le b-l<3.5t_0\), \(K'>0\) and \(K''<0\). Indeed, writing \(A=w/(w-t_0)\), the signs are those of \(A-\log(w/t_0-1)\) and \(2\log(w/t_0-1)-2A-A^2\), respectively. Hence the positive part of a tangent majorizes the zero-extended kernel. For a log-\(q\) subinterval starting at \(x\), take \(s=b-x\) by monotonicity of the continuous integral and the error. Use the tangent at \(s_0=\max(2t_0,s-5/6)\). If \(H=K(s_0)+K'(s_0)(s-s_0)\), \(d=H/K'(s_0)\), the integrated tangent against each exponential \(e^{-jt}\) is \(H/j-K'(s_0)(1-e^{-jd})/j^2\). Expand \(F_b\) as the finite exponential polynomial above. Taking suffix maxima of the resulting upper heights on log-\(q\) steps of at most \(1/8\) allows integration by positive differences against cumulative upper prime masses. Denote this bound on the unrestricted triple mass by \(I_q\). The normalized principal charge is at most
\[
 P=\frac{6b}{4v}\,I_q\,\frac{T}{G_*}\,\begin{cases}1+1/(e^l-2),&R>e^l,\\1,&R\le e^l.\end{cases}
\]
The conditioning and deletion factors apply at the square's model expectation before the positive integral.

For a log interval \([l,r]\), take \(H_q\ge\sum1/q\) and \(B_q=H_q(e^r-e^l)/2\). Define \(H_s,B_s\) the same way on the full support of a large-prime trapezoid. For any odd \(m\), the all-character mean square of a window with prime coefficients of size at most \(1/\sqrt p\) is at most \(H+B/m\). Indeed orthogonality pairs eligible odd primes in the same residue class, where consecutive distinct entries are at least \(2m\) apart. The diagonal gives \(H\). Summing \(2|a_ia_j|\le |a_i|^2+|a_j|^2\) gives the span bound. Coprimality exclusions and Mellin phases preserve it.

Let \(J_1,J_2\) integrate the nonprincipal large-prime envelope, and its square, against the absolute quadratic Mellin kernel on \(\Re s=1/2\). Use conductor bound \(2\log R\) for every \(m=[i,j]\). The Round 2 envelope applies to both identical smoothed windows with deletions at primes dividing \(Nm\). It includes prime-power corrections, the shifted zero count and its tail, and the three Mellin moments. Round 2 also proves the absolute Mellin transform bound for this same degree-four \(W_b\) correction. The principal character has already been accounted for by the Selberg expectation. [Explicit envelope and Mellin proof](CODEX_ROUND2.md) · [Identical trapezoids](CODEX_P9.md)

Two elementary pair sums suffice for the remaining moduli. Over odd \(i,j\le R\), \(\sum[i,j]^{-1/2}\le2R\) follows by writing \(i=ga,j=gb\) with \(g=(i,j)\), dropping coprimality, using \(\sum_{a\le x,\,a\ {\rm odd}}a^{-1/2}\le\sqrt x\) and \(\sum_{g\ {\rm odd}}g^{-3/2}\le2\). Similarly \(\sum[i,j]^{-1}\le(1+\tfrac12\log R)^3=:U\) by three odd harmonic sums. With \(|\rho_d|\le1\) and \(v/V_N(z)\le1\), these also bound the corresponding normalized, absolute-weighted pair sums. Use either both pointwise envelopes or one envelope and two mean squares via Cauchy–Schwarz. After \(\sqrt{x+y}\le\sqrt x+\sqrt y\), the normalized character charge is bounded by \(6ae^{-a/2}/(4v)\) times the smaller of
\[
 J_2(\sqrt{H_q}S_2+2R\sqrt{B_q}),\qquad
 J_1\left(\sqrt{H_q H_s}S_2+
 2R(\sqrt{H_qB_s}+\sqrt{B_qH_s})+U\sqrt{B_qB_s}\right).
\]
The orthogonality mean is divided by \(\varphi([i,j])\), including for imprimitive characters. This argument aggregates the whole Selberg square. The test-radius minimum is valid because each radius gives an upper count on all genuine prime endpoints in the band, including its own endpoint fee.

## Certificate, cross-checks and extent

On each starting cell the program rounds \(.093a\) and \(b/3+5/4\) to the nearest eighth for \(Z,Y\), subdividing if necessary. The one-medium bands go from \(Z\) to \(b-2Y\) in steps at most \(\max(4,a/12)\). For each band it tries \(\log R=a/4-i/8\) for even \(8\le i\le80\), choosing the smallest directed sum of principal, character and endpoint fees. All 110 accepted cells have \(3Y>b\). The optional three-large-prime branch of the script is unused in the theorem. The final lower integer is the ordinary lower integer minus the three summed upper integers. Exact rational arithmetic and 384-bit Arb enclosures are converted outward to integers over \(10^{62}\) using the exact dyadic endpoint.

| Closed range | Cells | Weakest closed cell | Strict lower margin in units \(XV_N(z)\) |
|---|---:|---|---:|
| [120,140] | 20 | [120,121] | 0.003772375477 |
| [140,160] | 11 | [142,144] | 0.000497144637 |
| [160,200] | 20 | [160,162] | 0.005208827217 |
| [200,250] | 17 | [200,203] | 0.006171458769 |
| [250,325] | 19 | [250,254] | 0.008725458764 |
| [325,400] | 13 | [325,331] | 0.010054301024 |
| [400,475] | 10 | [400,408] | 0.011388266260 |

The exact lower numerator on \([142,144]\), over \(10^{62}\), is
~~~text
49714463778183916071945829978843350826958251048541152722161
~~~
The driver checks every join and strict sign. Its SHA-256 for the canonical stream of all cell endpoints, cutoffs, directed budgets and selected radii is
~~~text
187f19a85b2db6f62c8bb0d3c93e51ef9d7b1c17b473815e17bd5d2aa948f717
~~~

Run from this directory with the project Python. All four commands exited zero in this round.

~~~sh
set -o pipefail
../../.venv/bin/python -B codex4_certificate.py | tail -8
../../.venv/bin/python -B codex4_checks.py | head -2
../../.venv/bin/python -B p8_weights.py | tail -3
../../.venv/bin/python -B p8_certificate.py --one-piece | tail -2
~~~

The second command checks the Selberg principal expectation, conditioning, the first-moment identity and the denominator bound for 12 exact small cases. It also compares a production bin with a separate prime-by-prime rational recursion for all 64 deletion masks and all 513 conductor states on that bin, using the same incoming state. A second reader separately attacked the head normalization, tuple truncation, missing or deleted children, both Selberg estimates, spectral norms, endpoint charges, and theorem joins. That reading did not independently implement the 110-cell certificate. The P8 replays checked the 16 head subsets, 65 head intervals, the prime-product bound and the one-piece endpoint at 475 (margin \(>0.0014486167\)). For the 102 older cells we rely on the Round 3 referee's exact full replay. These checks describe the scope of the evidence for the draft. Context7 had no version-specific entry for python-flint 0.9.0. The installed version and tagged dyadic endpoint implementation were checked directly. [Tagged python-flint source](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

## Short novelty re-check, 2026-11-29

The public repository API returned commit d5de7d8279fa276736c7413eae9557bd59670378, and the Zenodo API returned the corresponding all-even deposit. Its public cell budgets and programs supply no inputs to the new certificate. Chen switching, the Selberg square and its optimizer, Buchstab iteration, and the use of smoothed prime triples all have prior art. The local P9 manuscript already uses the symmetric tangent convolution. A separately completed local P7 covers \([312.8,828]\). The new interval that closes the workspace gap is \((120,312.8)\). The certificate continues through 475 to allow the simpler P8 join. [Public Section 4](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/tree/d5de7d8279fa276736c7413eae9557bd59670378/section-4) · [Halberstam](https://www.numdam.org/article/AST_1975__24-25__281_0.pdf) · [P7](CODEX_P7.md)

Searches included “Chen prime plus squarefree semiprime every even integer Dirichlet GRH”, “Selberg switched sieve explicit least common multiple first moment”, and “optimal weights absolute sum Buchstab grouped prime tuples”. We checked the source repository, the archive, arXiv and indexed GitHub (including openai/math), Hexagon, Preprints.org, OpenReview, ResearchGate, Scholar and author-hosted results. Related work includes a formal switched Selberg-square count and a 2026 restricted Chen sieve with factorability obstructions. The Bordignon–Starichkova and Bordignon–Johnston–Starichkova thresholds, and the 2026 Hubbard parameter refinement, address explicit large-number regimes. This search did not locate the same directed bridge. The contribution claimed is the independent construction combining the decreasing-tuple bin bound, explicit absolute Selberg-weight moment with small-divisor cancellation, and continuous coverage through the two joins. Priority for the component estimates remains undetermined. The unconditional threshold remains unchanged by this calculation. [Switched Selberg square](https://subfish-zhou.github.io/goldbach-lean/blueprint/chap-chen.html) · [Restricted Chen sieve](https://www.preprints.org/manuscript/202611.0694) · [GRH journal theorem](https://doi.org/10.1007/s11139-024-00866-x) · [Unconditional theorem](https://arxiv.org/abs/2207.09452) · [2026 conditional refinement](https://hexagonmath.org/2610.00560v4)
