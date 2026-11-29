> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

PARTIAL RESULT
Assuming Dirichlet GRH, we independently certify the prime-plus-squarefree-almost-prime conclusion for every even N with 58 ≤ log N ≤ 60. Two closed intervals replace 154 archived cells.
The middle range outside [58,60], the complete all-even audit, and an unconditional improvement remain open.

## Certificate

Write L=log N, X=N/6 and V=V_N(z) for the ordinary sieve product defined below. The table gives lower bounds for the ordinary budget and final margin, and upper bounds for the switched costs, all in units XV. The endpoint costs are below 10⁻⁴⁰ in each row. The last column uses the full directed integers before display rounding.

| Closed L interval | Ordinary ≥ | Switched principal ≤ | Switched character ≤ | Margin > |
|---|---:|---:|---:|---:|
| [58,59] | 0.171662103 | 0.156362295 | 0.008819340 | 0.006480469706 |
| [59,60] | 0.192150349 | 0.178036991 | 0.006500049 | 0.007613309765 |
| [949/16,15185/256] | 0.198053331 | 0.163143926 | 0.004936678 | 0.029972728356 |

The third row independently checks the bottleneck identified in round 1. Its archived mixed row gives 0.166386680 and 0.008884743 as upper bounds for the two switched terms. The public cells covered by the first two rows number 2, 16, 16, 16, 16, 32, 32 and 24 in runs 005–012. Their individual printed columns are not inputs. For comparison the same construction on the unsplit [58,60] supplied ordinary ≥0.171646717, principal ≤0.178036991 and character ≤0.010535129. That lower-bound calculation fails to certify positivity. [Archived commands](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/commands.txt) · [Bottleneck row](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/runs/009.log#L2-L15)

We keep the public pointwise Chen inequality, Rosser support and complementary prime windows. We change the ordinary progression estimate and its conductor accounting, sum the two large-prime reciprocal measures by convolution for the principal term, and keep the short norms together at each effective spacing modulus for the character term. All numerical budgets are computed locally from integers and Arb intervals. The result is an alternative certificate for an already claimed range. [Pinned analytic construction](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/analytic-bounds.tex)

## Pointwise reduction

On each cell [a,b] fix Z=11/2, Y=165/8, z=exp Z, y=exp Y and h=1/8. Put H₀=∏_{3≤p≤47}p over primes. Restrict the **entire ordinary sequence from the outset** to (t,NH₀)=1, with weight Λ(t)(t/N)(1−t/N) for 1≤t<N and complement m=N−t. This common deletion makes all extensions of a head character agree in the ordinary sums. Further restricting potential prime summands preserves the desired existence implication.

Sift odd primes ≤z out of m. On each surviving m take weight 1 minus half its number of prime divisors in (z,y], minus the number of primes whose square divides m. Repeated-factor complements have coefficient ≤0. A squarefree m with at least four prime factors has at least two in (z,y], since z y³>exp b. Also y³>exp b, so a surviving false triple with positive coefficient has exactly one medium prime q and two distinct larger primes, and its coefficient is 1/2. Deduct the contributions of these triples with prime t, all proper prime powers t and m=1. Each desired representation had coefficient at most one. A positive balance implies a prime t with m prime or a product of two distinct primes.

For p odd use g(p)=1/(p−1) if p∤N, and zero otherwise. Then V is ∏_{p≤z, p odd}(1−g(p)); v denotes its all-odd-prime lower bound. A supported squarefree modulus is built in decreasing prime order with tick j(p)=ceil(8 log p). Start with capacity k, spend j per prime, and require remaining capacity >3j before each odd step for the upper sieve and each even step for the lower sieve. Accepted coefficients are μ(d). In exact inclusion–exclusion the first discarded prefix and all its continuations sum to zero or its own sign for each integer, giving the stated upper/lower inequalities. The unchecked step has sufficient capacity after a checked one. At a lower root require k≥44, the largest allowed tick at z.

Let G⁺=(V⁺−V)/V and G⁻=(V−V⁻)/V for the signed local sums. Adding a prime of density g takes an accepted parent gap to (G_parent+g G_child)/(1−g), using the opposite parity at k−j. At a failed upper branch put 1 in place of the child gap. This follows by splitting the signed sum at that prime. Every reachable gap is nonnegative and nondecreasing in every g. Invalid lower states below the current prime cost cannot be reached from a valid upper ancestor. These facts justify all-prime gap bounds even with primes deleted.

## Ordinary budget

For a primitive character of conductor f and parity κ, inverse Mellin transformation of the quadratic weight uses T(s)=Nˢ/((s+1)(s+2)). Shift −(L′/L)(s,χ)T(s) from Re s>1 to Re s=−1/2. The pole at 1 supplies X for the principal character. Zeros ρ=1/2+iγ contribute at most √N times Bχ=Σρ 1/|(ρ+1)(ρ+2)|; the possible trivial zero at 0 costs at most 1/2. The contour can be closed at heights avoiding zero ordinates, where the logarithmic derivative is O(log²(f(2+|t|))) on the bounded strip, by the completed Hadamard product and the local O(log(f(2+|t|))) zero count. Thus the quadratic kernel kills the horizontal edges.

Here is a uniform bound adequate for these cells. Put α=1.93, σ=2.43. The geometric mean of γ²+9/4 and γ²+25/4 is at least γ²+15/4≥γ²+α². At σ the real completed logarithmic derivative gives

$$
B_\chi\le\frac{1}{\alpha}\left(\frac{\log(f/\pi)+\psi((\sigma+\kappa)/2)}2
+\Re\frac{L'}L(\sigma,\chi)+\delta\left(\frac1\sigma+\frac1{\sigma-1}\right)\right)
\le 0.26\log f+0.5.
$$

Here δ marks the principal primitive character. In the Hadamard expansion use the entire completion, with s(s−1) included for ζ. Subtract at a regular critical-line point where the functional equation and GRH give zero real part for the logarithmic derivative and each inverse zero difference. For the numerical bound use ψ(x)≤log x, and |L′/L|≤Σ_{n≥2}log(n)n^(−σ)≤1/(σ−1)²+1/(eσ)<.66 by unimodality. For ζ its derivative ratio is negative, and κ=0.

On the left line the functional equation gives |L′/L|≤log f+2 log(4+|t|)+20. Indeed the reflected Euler series is bounded by 1/(1.5−1)²+1/(1.5e). Shift the left gamma argument once using ψ(w)=ψ(w+1)−1/w, at cost ≤4. Both positive-real-part arguments now have real part at least 3/4. Binet's integral gives |ψ(w)−log w|≤1/(2 Re w)+1/(12(Re w)²), since its remainder kernel lies between 0 and t/12. These bounds imply the displayed constant. The Mellin denominator on this line has reciprocal ≤1/(t²+1/4). Integrating the logarithm by splitting at |t|=1 gives an error <100 N^(−1/2) for log f≤32, hence <1. Imprimitive extension and our common deletion remove at most ω(N)+ω(M)+14 chains for a modulus M, each of weight ≤b/4. Since M is odd, log M≤32, and ω(N)≤1+b/log 3, the total cost of chains, residue at zero and left-line error is <2000. Thus the uniform progression fee per primitive character, after division by √N, is at most .26 log M+.5+2000 exp(−a/2). [Dirichlet functional equation](https://dlmf.nist.gov/25.15) · [Digamma integral](https://dlmf.nist.gov/5.9)

For an outer prefix v₁ of primes >47 (distinct from the volume v) write d=v₁c with c on the head primes ≤47. Fold the signed small-prime coefficient C_u=Σ_{c:u|c} λ(v₁c)/φ(c) at each head conductor u before taking absolute values. Characters on v₁ are unrestricted, characters on u are primitive. With an additional qᵉ, e=1,2, q>z, use all characters on qᵉv₁. Orthogonality supplies the factor 1/φ(qᵉv₁); the total absolute fee is bounded by |C_u|∏_{p|u}(p−2) times the per-character fee with M=qᵉv₁u. The ordinary principal character is included, with X subtracted in the error and the local density handled by the signed main term. For the lower sieve drop qᵉ.

For deletion of a head prime p|N, C'_u=C_u−C_{pu} for p∤u. If a nonnegative cost F(u) satisfies F(pu)≥F(u)/p, then

$$
\left(1-\frac1{p-1}\right)\sum_{p\nmid u}\varphi(u)|C'_u|F(u)
\le\sum_u\varphi(u)|C_u|F(u).
$$

Indeed φ(pu)=(p−1)φ(u) and (p−1)/p≥(p−2)/(p−1). Iterate. The deleted product exactly supplies the head-prime discount available from 1/V. For the ordinary fee F(u) includes D(u)=∏(p−2)/(p−1) and a nonnegative increasing affine log cost, so the hypothesis holds. Deleted outer prefixes can be added back with their nonnegative bounds. This proves uniformity in N. The amount ∏(p−2)=φ(u)D(u) occurs only once in the computation.

`codex2_support.py` builds the two minimum required capacities of each head subset by adjoining its largest prime of cost j. From old thresholds U,D the new ones are max(3j+1,j+D), j+U. A signed superset sum over masks gives the exact C_u over denominator ∏(p−1). `codex2_ordinary.py` sums their primitive counts and rounded-up log-u moments; for each larger accepted prime it adds the child mass and adds the child moment plus j times that mass. At capacity k the lower loss is G⁻ plus normalized progression fees. An upper subtraction for a bin with q of tick j uses its local mass times 1+G⁺, plus the fees for its exact prime count. Its log-modulus bound adds ej/8. Minimize each upper cost over 0≤k≤256−ej, and the lower loss over 44≤k≤256. These are choices of valid sifted inequalities for each bin.

A segmented Eratosthenes sieve counts primes in subintervals of log width 1/1024. With integer left endpoint m₀=floor(exp(left)), each q contributes at most 1/m₀ to the q density and 1/(m₀(m₀+1)) to the q² density. The 46,319,851 primes in (z,y] also pass an independent quotient-table prime count. Halve the first upper sum. Use the finite square sum through Q=exp(12). Beyond Q apply the round-1 square lemma: on a surviving m=q²k, (k,6)=1 and for A=N/q²≥1 the sum of (k/A)(1−k/A) is ≤A/18+1/4. This follows from the periodic counting discrepancy in round 1 or the referee's two exact residue-class polynomials. With Λ≤L and Σ_{q>Q}q⁻²≤1/floor Q, the main tail costs at most b/(3v floor Q). There are at most √N sampling errors, √N proper-prime-power roots (each entire chain ≤L/4), and one unit complement. These cost at most 9a exp(−a/2)/(2v) in total. [Round-1 proof](CODEX_ROUND1.md) · [Independent square lemma check](REVIEW_of_CODEX_ROUND1.md)

## Switched principal term by convolution

Set x=qrs/N and W(x)=x(1−x)(1−Σ_{j=1}⁴ xʲ/(bj)) on [0,1], zero outside. It majorizes x(1−x)log(N(1−x))/L on the required prime endpoints by the log series. Divide log q∈[Z,b−2Y] at fractions .54 and .8, rounding the interior breaks down to multiples of 1/48. For a group starting at l, let T=(b−l)/2, η=min(.8,(T−Y)/2) and U=b−l−Y. The upper-sieve capacities are 184,174,166, respectively, and their log cutoffs are sᵢ=floor((kᵢ−1)/3)/8. All have Z≤sᵢ<Y−.025.

Let h_T be 1 through T, decrease linearly to zero at T+η, and stay zero thereafter. For r,s≥exp Y, the two ordered families have weights h_T(log r)h_T(log s)/4 and h_T(log r)(1−h_T(log s))/2. On product support at most one log exceeds T. After symmetrizing r,s the combined coefficient is exactly 1/4, including the diagonal. Distinct pairs therefore have coefficient 1/2. For the Mellin estimate extend the all-short last variable with a lower ramp of width .01 at Y. The designated-long last variable has plateau [T+η,U], lower width η and upper width .8. Beyond U its product weight vanishes. The only positive overhang has Y₀=Y−.01≤log s<Y, where its ordered coefficient is already ≤1/4. The middle variable stays sharp at Y. Consequently the principal contribution is bounded by the unrestricted ordered rectangle log r≥Y, log s≥Y₀ with coefficient 1/4. This bound includes repetitions.

For each extended product the upper sieve principal density is the signed local sum at g(p)=1_{p∤Nqrs}/(p−1). Its relative gap is at most the all-prime G⁺. Only q can remove a further prime, costing ≤1+1/(q−2) when q≤exp sᵢ. The ratio V_N(exp sᵢ)/V_N(z) is bounded by the all-prime interval product divided by the survival factors for the first k primes of that interval, where their product ≤exp b and adjoining the next would exceed exp b (or all primes fit). This many smallest primes maximize the correction, since N≤exp b. The positive gap recurrence above computes this principal multiplier directly.

Write dμ(v)=Σ_p p⁻¹δ_{log p}(dv). With ell=L−log q, put F(t)=e^(−2t)(1−e^(−t))(1−Σ_{j=1}⁴ e^(−jt)/(bj)) on t≥0 and zero otherwise. Then the normalized product weight W(qrs/N)/N equals F(ell−log r−log s)/(qrs). Replacing both reciprocal measures by dv/v gives

$$
I(\ell)=\int_0^{\ell-Y-Y_0}F(t)K(\ell-t)\,dt,\qquad
K(w)=\frac1w\log\frac{(w-Y)(w-Y_0)}{YY_0},\quad w>Y+Y_0.
$$

Take K=0 below its support. This is the exact convolution of the two truncated densities. Throughout these cells w≤b−Z<4Y₀; the logarithm is ≤2 log 3 while w/(w−Y)+w/(w−Y₀)≥8/3, so K increases.

Under RH the absolute error in cumulative reciprocal prime mass from log v plus the Mertens constant at log abscissa v is ≤ε(v)=3v exp(−v/2)/25. For any translate and half-line restriction of F, its total variation after extension by zero is ≤D_F=(4/27)(2+H₄/b), H₄=25/12. Indeed e^(−2t)(1−e^(−t)) is unimodal of height 4/27, and the other factor lies in [0,1] with variation H₄/b. Stieltjes integration by parts first in s and then in r bounds the error in the double integral by

$$
D_F\left\{\epsilon(Y_0)\left[\log\frac{\ell-Y_0}{Y}+2\epsilon(Y)\right]
+\epsilon(Y)\log\frac{\ell-Y}{Y_0}\right\}.
$$

The first bracket bounds the remaining outer prime mass; the second is the remaining continuous mass, by interchanging the integrations. This also controls the lower endpoints. Use zero when ell≤Y+Y₀. Both integral and upper error increase with ell. [Lee–Nosal, Theorem 1.2(3) and Corollary 1.3(5)](https://arxiv.org/html/2312.05628)

`codex2_principal.py` uses log-q and t steps 1/16. For t it uses K at the left t endpoint and the exact integral of the exponential polynomial F over the step. For q it evaluates at the left log q and L=b. The resulting upper step heights, including the q correction, are rounded upward and checked to decrease. Positive successive height differences times cumulative prime masses sum the charge without accumulating a fresh discrepancy on every subinterval. The factor before the principal multiplier is 6b/4.

## Switched character term

Fix a group and let v₁ be an outer prefix, u its head conductor. Define

$$
D(u)=\prod_{p\mid u}\frac{p-2}{p-1},\qquad
C(u)=\prod_{p\mid u}\frac{2-3/p}{p-1},\qquad m_*=\frac{v_1D(u)}{C(u)}.
$$

Every variable prime exceeds 47, including in the lower ramps. Extending a character on u to a head modulus c changes none of its three values. Thus exactly the same signed C_u as above occurs, with the harmless phase on N. Use all characters modulo v₁ and primitive characters modulo u, normalized by 1/φ(v₁u), excluding only the globally principal one from the remainder. In particular v₁=u=1 contributes zero. The primitive character inducing each remaining character has conductor f≤v₁u and is nonprincipal.

For a prime window with coefficients bounded in absolute value by h(log p)/√p, with nonincreasing h≥0 on its interval [A₀,U₀] in the prime variable, let H bound Σh²/p. The all-character squared sum at any odd modulus d has off-diagonal cost ≤B₁/d where

$$
B_1=\sum_p\frac{h(\log p)}{\sqrt p}\int_p^{U_0}\frac{h(\log x)}{\sqrt x}\,dx.
$$

For each smaller p, the larger companions are spaced by 2d, and the decreasing integral bounds their sum, in both pair orientations. A second valid coefficient is H(U₀−A₀)/2: use 2|a_p a_{p'}|≤|a_p|²+|a_{p'}|² and count the companions on both sides. `spacing` uses both. Mesh-1/8 upper step heights, harmonic masses, e^(right/2), and the remaining step integral starting from the left endpoint majorize B₁. For prime masses through log 12 the code encloses the sum of reciprocals over an exact prime sieve. Above 12 it takes the smaller of the two-endpoint harmonic estimate and partial summation of the theta estimate in Lee–Nosal (3). The latter adds [x e^(−x/2)+y e^(−y/2)+(y−x)(x+1)e^(−x/2)]/25 to log(y/x) on [x,y], since (t+1)e^(−t/2) decreases there. The rational positive log endpoints exponentiate to nonintegers.

The primitive local projector on two distinct eligible primes differing by n is 1_{v₁|n}∏_{p|u}(1_{p|n}−1/(p−1)). Its diagonal is D. Multiplication of the absolute value by φ(u) leaves ∏_{p|(u,n)}(p−2), expanded with nonnegative factors 1+(p−3)1_{p|n}. Apply the off-diagonal bound at each resulting modulus v₁d, d|u. Since ∏_{p|u}(1+(p−3)/p)/φ(u)=C(u), the squared norm is at most D(u)(H+B₁/m_*). This holds for omitted primes and arbitrary Mellin phases. Including the globally principal term in a short squared norm only increases it.

Let P_s and P_r be pointwise nonnegative envelopes for the smoothed long and middle prime sums. To produce P_r, smooth the sharp middle lower edge at Y over width .025, keeping its upper ramp η. The difference has only one lower strip, bounded by H_e,B_e on [Y−.025,Y]. Let J and K₂ integrate P_s and P_s P_r against the absolute Mellin measure on the critical line, excluding the outside √N factor. For a given pair (v₁,u) our bound before multiplying by φ(u)|C_u| is

$$
D(u)\sqrt{H_q+B_q/m_*}\,
\min\left\{\sqrt{H_r+B_r/m_*}\,J,\quad K_2+\sqrt{H_e+B_e/m_*}\,J\right\}.
$$

This follows by Cauchy–Schwarz over characters at each frequency. A pointwise bound used as a norm carries √D. Both choices keep the same sharp-middle principal term. After inserting the square roots of D into the two norms, each norm grows relatively by at least 1/√p when a head prime p is added: the D and C multipliers are each ≥1/p. The explicit envelopes increase with the log-modulus cap. The sum, product of the two norms, and minimum therefore obey the deletion inequality for F above. The comparison takes place **before** frequencies or conductor coordinates are put in bins.

For a specified outer bin of tick j with n primes, choosing t adjacent primes in sorted order has multiplicity binom(n,t). The outer recursion retains the total tick S and length n₁, testing every prefix. Hence (S−n₁)/8≤log v₁≤S/8. For the head use ceil(8 log u) and floor(8 log(D/C)), with zero for the empty modulus. Aggregate the exact weights φ(u)D(u)|C_u| by rounding log(v₁u) upward to a half unit and log m_* downward to a quarter unit. This preserves the upper direction while allowing the minimum and both unsplit square roots to be evaluated for each band. The three capacities have respectively 634, 550 and 485 occupied bands. For a small test at capacity 40 the only upper-support primes are 3,5. On masks 1,3,5,15 with denominator 8 the signed entries [8,−4,−2,1] have superset sums [3,−3,−1,1]. Removing the global principal and using primitive multiplicities gives 9/8, checked by the program.

### Independent spectral envelopes

For a plateau [A,U] with linear widths w,h, put t=A−w, T=U+h, and φ(x)=G(x)/x for the trapezoid G. Its area is log(U/A)−(t/w)log(A/t)+(T/h)log(T/U). Write M(z) for the decreasing upper bound for |φ̂(z)| formed from this area and, at z>0, the sum of min(mᵢ,vᵢ/z)/z over the three successive pieces of φ′. The triples of masses and variations (each piece extended by zero) are

$$
\left(\frac1A,\frac1A-\frac1U,\frac1U\right),\qquad
\left(\frac2{wt},\frac2{A^2},\frac{2T}{hU^2}\right).
$$

They follow by integrating the absolute derivative and using monotonicity on each piece; one more integration by parts supplies vᵢ/z. In particular M(z)≤(Σvᵢ)/z². The explicit formula for ΣΛ(n)χ(n)n^(−1/2−iτ)φ(log n) gives the transforms at γ−τ with negative sign and the trivial-zero terms. To see this, shift −L′/L times the bilateral Laplace transform of the compact test past the zeros. Two integrations by parts give quadratic height decay on bounded strips. On successively farther negative half-integer lines the transform decays exponentially in the shift because t>0, dominating its polynomial prefactors and the logarithmic derivative from the functional equation. Only nonprincipal primitive characters occur.

For α∈{.75,1,1.25,1.5} set σ=1/2+α. Uniformly in real v₀ the completed derivative bounds Σ_γ α/(α²+(v₀−γ)²) by [log f+log(4+|v₀|)+g]/2. Indeed Binet's remainder gives Re ψ(w)≤log|w|+1/(12(Re w)²) at w=(σ+κ+iv₀)/2. At each Euler factor of modulus r=p^(−σ), Re(−ξ/(1−ξ))≤r/(1+r), including ramified factors by omission. Use

$$
g=\max\{0,\,2D_\sigma+1/(3\sigma^2)-\log(2\pi)\},\qquad
D_\sigma\ge-\frac{\zeta'(\sigma)}{\zeta(\sigma)}
-\sum_{p\text{ among the first }31}\frac{2\log p}{p^{2\sigma}-1}.
$$

The discount uses r/(1+r)=r/(1−r)−2r²/(1−r²). The script sums the two zeta series through 256, bounding the negative derivative tail from above by its decreasing integral from 256 and the zeta tail from below by its integral from 257. This gives the indicated upper bound even for ramified χ, by the all-prime envelope. The real constant in the Hadamard formula cancels as in the ordinary proof.

For Z_τ(x)=#{|γ−τ|≤x} use either the single centered kernel with coefficient (α²+x²)/(2α), or integrate the preceding inequality over [τ−x−e,τ+x+e]. Every counted zero contributes at least atan(e/α)+atan((2x+e)/α) by concavity and symmetry. The resulting coefficient is (x+e) divided by this sum; its additional log offset is log(1+(x+e)/8). This follows from Jensen's inequality, since the average absolute shift is (x+e)/2 and 4+|τ+v₀|≤(4+|τ|)(1+|v₀|/4). The local option has zero offset. The script tries e/α∈{1/2,1,2,4,8}. Each option is a full affine upper bound in log f+log(4+|τ|); a float only selects one valid pair of coefficients. It never supplies a certified value.

Starting at x=0, step by max(1/20,x/16) up to E=65536. Round M(x) up on the 10⁻⁶² grid. Weight each centered count at the right endpoint by the nonnegative difference between consecutive heights (set the final height to zero). These positive steps dominate the Fourier sum through E. On shells R<|γ−τ|≤2R, R=2ᵏE, the integrated bound at α=1,e=2 gives Z_τ(2R)≤4R[log f+log(4+|τ|)+g+log(2R)]. Summing (Σvᵢ)Z_τ(2R)/R² gives the code's tail 8(Σvᵢ)/E times [log f+log(4+|τ|)+g+log(4E)].

The trivial zeros cost at most area·e^(−t/2)/(1−e^(−2t)). For prime squares charge half the prime harmonic mass on [t/2,T/2]. For exponents k≥3 sum the integer bound [e^(−ka/2)+e^((1−k/2)a)/(k/2−1)]/k with a=max(t/k,log 2), by the decreasing integral test. Starting at k=25 use a geometric majorant with ratio 1/√2 and the denominator at 25. Omitted primes dividing N v₁u cost ≤(b+log(v₁u))e^(−t/2)/t. This yields P=c+d log(v₁u)+s log(4+|τ|), with nonnegative coefficients, as used in J and K₂.

The Mellin transform of W is K₀−Σ_{j=1}⁴ Kⱼ/(bj), Kⱼ=1/((s+j+1)(s+j+2)). On Re s=1/2 its modulus is ≤|K₀|. In fact Re(K₀/Kⱼ−1) has the sign of j[(4+j)15/4+(4−j)τ²], so |1−Kⱼ/K₀|≤1. Write the normalized transform as the convex combination of 1 and the four numbers 1−Kⱼ/K₀. With v'=4/(4+|τ|), the positive half-line density of |K₀| becomes

$$
\frac{16\,dv'}{\sqrt{(64(1-v')^2+9v'^2)(64(1-v')^2+25v'^2)}}.
$$

On 2,048 equal subintervals [i,j] of [0,1] use 64(1−j)²+c i² as a lower denominator factor. Integrate each of log(4/v')⁰,¹,² exactly against this upper constant (the primitive at 0 is zero), and divide by π for both half lines. These three moments bound the integrated affine and quadratic envelopes above. Mellin inversion contributes √N, the conversion contributes L, and division by XV gives the group multiplier ≤6a exp(−a/2)/v. Finally, for each genuine small prime t≤exp sᵢ uniqueness of the **original sorted** triple from N−t gives an endpoint cost ≤6b exp(2(sᵢ−a))/v, using the extra quadratic factor t/N. Sum over three groups. This proves the stated positive lower bounds.

## Exact certificate and reproducibility

Run locally from this folder with Python 3.12 and python-flint 0.9.0:

```sh
python3 -B codex2_certificate.py
```

The driver checks the prime count and small signed-conductor test, then asserts strict positivity after subtracting upward-rounded upper costs from a downward-rounded ordinary budget. The exact lower-margin numerators, over 10⁶², are

```
[58,59]                 648046970637401943412463019376992761787240803601444552933160
[59,60]                 761330976571439183719507904509258648569055896613399347661636
[949/16,15185/256]      2997272835614787455668829044888803274953532148525422919059829
```

The driver exited zero. Arithmetic uses rational endpoints, exact integer sieve counts, exact signed subset sums and 256-bit Arb enclosures. It takes floors only when the enclosing ball has a unique integer floor, and all outer budgets use directed rounding. It reads no archived logs, numerical columns or verifier modules and makes no network calls. This round used the requested interpreter without a niceness adjustment. Context7 reported its monthly quota, so the installed Arb APIs were checked against the tagged source. An independent adversarial reading checked the head deletion, common omission, endpoint symmetry, discrepancy transfer and zero-count tail; the certificate has not been formalized in Lean. [python-flint 0.9.0 Arb implementation](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

## Referee corrections carried forward

* In the pinned V4 argument one first multiplies the **full positive zero-count factor** by the interval masses, adds the other costs, and only then clips the resulting constant coefficient. The primitive count and log-moment costs both require monotonicity. In round 1's ordinary upper subtractions, head chains must be deleted from the true sifted sum before applying the upper sieve. This round's common deletion precedes the entire ordinary pointwise inequality.
* Round 1's integer-tail proof permits 1/floor x; its implementation uses the weaker 1/(x−1) above its prime table. Round 2 uses 1/floor(exp(12)) for the integer tail. The switched endpoint counts original sorted triples. The earlier log parser checked its reconstructed charges against recorded candidates. The referee separately checked their cutoff and ramp admissibility. This round checks the fixed group cutoffs directly.
* The round-1 bridge command is a recorded input; its comparison with its own header does not independently pin it. The round-1 kernel test encloses the pole coefficient; exact equality 7/12 follows from 1/4+1/4+1/12. The referee's attempted priority change was denied by macOS, with inherited niceness 15. No assertion about a former folder state is needed. The four or five retained round-1 printed inputs remain dependencies of the **old** across-range table. [Round-1 referee report](REVIEW_of_CODEX_ROUND1.md)

## Literature and scope, 2026-11-28

We checked the all-even archive, the pinned Section 4 source, and web-indexed results for “The global 1+2 Goldbach conjecture” with “independent audit”, “Chen Goldbach switched sieve prime reciprocal convolution”, and “primitive conductor spacing signed Rosser exact cell”. Queries covered arXiv, Zenodo, GitHub including openai/math, Hexagon, Preprints.org, OpenReview, ResearchGate and Scholar-indexed results. The Our Proof Project already claims this entire range under Dirichlet GRH. The separate Lean Chen project states a sufficiently-large theorem. The search found no matching independent certificate with this two-cell partition, reciprocal-measure principal integral and the displayed effective-modulus budgets. This comparison establishes no priority or optimality claim. The Bordignon–Starichkova journal GRH threshold is exp(exp(14)); the earlier preprint quoted in STATEMENT.md uses 15.85. Neither an unconditional threshold improvement nor a global all-even proof is claimed here. [Public all-even archive](https://zenodo.org/records/24603388) · [Lean Chen project](https://github.com/subfish-zhou/goldbach-lean) · [Bordignon–Starichkova journal paper](https://link.springer.com/article/10.1007/s11139-024-00866-x)

The next adjacent test is 60≤L≤61.875, where fixed Y approaches the transition at L=3Y. Above that transition the first factor can also be large, and the zero-medium family must be restored.
