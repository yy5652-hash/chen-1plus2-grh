> **Superseded (29 November 2026).** This working report is kept for the record. Use [`paper/main.pdf`](../paper/main.pdf) instead. An external AI-assisted referee found problems in the written argument, all corrected in the paper without changing any constant:
> - The global tangent bound H(t) ≤ H(1) + (t−1)H′(1) is **false** below t = 1. See Lemma 5.1 of the paper for the repair.
> - The mass-comparison hypothesis must use the actual coordinate W(x) log x / W(p). See Proposition 3.3 and Lemma 3.4.
> - The adaptive certificate needs the general slab-domination proof. See Lemma A.1.
> - Some quoted ranges were too wide. See Lemmas 2.2 and 2.5.

CERTIFIED UNDER DIRICHLET GRH — adaptive P8 deterministic weights.
One closed interval covers every even N with 200 ≤ log N ≤ 468.438103. The normalized representation weight exceeds 0.01837997 throughout.
P9, P12 and P8 together leave only 60 < log N < 200 in the independent STEP 1 bridge. Independent referee review remains open.

## Certificate

Write \(L=\log N\), \(z=N^a\), \(y=N^b\), \(x=N^d\), where \(a=47/500\), \(b=1/3\), \(d=17/100\). Use \(x\) for the switched sieve. Put
\[
 g_p=1/(p-1),\qquad
 C_*=2e^{-\gamma}\prod_{p>2}(1-(p-1)^{-2}),\qquad
 U_N=C_*\prod_{p\mid N,\,p>2}(1-g_p)^{-1}.
\]
In units \(\Theta=NU_N/(6L)\), the following single row bounds the sum of \((\log v)(v/N)(1-v/N)\) over primes \(v\) for which \(N-v\) is prime or a product of two distinct primes.

| Closed range of \(L\) | Ordinary lower bound | Switched upper charge | Elementary upper charge | Uniform margin |
|---|---:|---:|---:|---:|
| [200, 468.438103] | > 2.31603082783 | < 2.29654307444 | < 0.00110777354 | **> 0.01837997** |

All four bounds hold simultaneously throughout the interval. The number of qualifying prime summands exceeds \((2/3)(0.01837997)U_N N/L^2\), since each contributes at most \(L/4\). The right endpoint is the previously certified closed P8 endpoint. [P8](CODEX_P8.md) · [P9](CODEX_P9.md)

## 1. The P8 weights and the moving modulus budget

The sieve variables are divisibility indicators at actual odd primes \(p\nmid N\). Their independent comparison model has means \(g_p\). For a prefix \(P\), put \(V_P=\prod_{p\in P}(1-g_p)\). A state has an outer squarefree modulus \(m\) coprime to the prefix and to \(N\). The reference mass after sifting is \(M V_P/\varphi(m)\), where \(M\) is the source mass used for that sieve. Write \(u,l\ge0\) for bounds on upward and downward deviations in units of this reference mass.

Use P8's two children. At prime \(p\) the upper polynomial is \(U_m-I_p A_{mp}\), and the candidate lower is \(A_m-I_p U_{mp}\), with all children on the old prefix. Both signs bracket the survival indicator pointwise. For \(I_p=1\) the two copies of the old true indicator cancel, and for \(I_p=0\) the old brackets apply. A lower node may return zero. Monomials in the two branches have distinct supports with or without \(p\), hence coefficients stay in \(\{-1,0,1\}\).

P12 changes the stopping parameter. For a lower child we retain the candidate when its **model mass after charging its certified progression error** is positive. Otherwise we can close that branch. A positive certified lower witness also has positive ordinary model mass, since the same comparison bounds apply to the frozen choices with all progression errors zero. On the first five primes we use P8's original model-positive raw-cap polynomials directly. At a subsequent prefix through 43 an exact full-cap P8 head is another possible witness. The choice is deterministic for the state and precedes evaluation on any integer. This is the adaptive version of the P8 mechanism. P8's fixed-parameter scalar inequality established its separate upper half-line.

At an eligible prime write \(R_p=(1-g_p)^{-1}\). Subtracting the opposite child, and dividing by the new model mass, gives the bounds
\[
 u'\le R_pu_m+(R_p-1)l_{mp},\qquad
 l'\le\min\{1,R_pl_m+(R_p-1)u_{mp}\}.                       \tag{1}
\]
Here the left sides denote deviations that need to be bounded. The one in the lower bound is the zero polynomial. A deleted prime leaves the old deviations valid. States beyond \(\log m=L/2\) supply just this lower witness. Consequently a requested upper witness beyond the grid causes its parent lower to close. An exact head can add at most the product of the odd primes through 43 to the modulus as a multiplicative factor.

**Finite start.** For \(3,5,7,11,13\), enumerate every eligible subset and every cap given by a subset product of the five primes, including 1. P8 gives polynomials \(P=\sum_e\lambda_e I_e\) and exact masses \(\sum_e\lambda_e/\varphi(e)\). The driver verifies both signs on all divisibility patterns, the mass, support and coefficient restrictions. For each conductor subset \(v\) form
\[
 C_v=\sum_{v\mid e}\lambda_e/\varphi(e),\qquad
 B_P=V_P^{-1}\sum_v |C_v|\prod_{p\mid v}(p-2).
\]
In this display \(V_P\) is the survival volume of the eligible head. On unit residues, expanding each class indicator by character orthogonality gives the same phase for every occurrence of a fixed character. Its combined coefficient has magnitude \(|C_v|\). This proves the fee multiplier \(B_P\) relative to the unsifted outer-modulus fee. Section 4 supplies unit residues for the switched source. Take maxima of the one-sided model excess and of \(B_P\) over all deletions and round the latter up to an integer. Take the least resulting bound over caps separately for each sign. For example the resulting upper options include spectral multiplier 6 with model excess below 0.455, as well as the exact model with multiplier 32.

For an exact head of \(h\) eligible primes every conductor subset contributes folded absolute mass \(V_P\), because at a prime the total nonprincipal magnitude equals the principal magnitude \(1-g_p\). Thus the relative multiplier is \(2^h\). The average extra log conductor is half the log head product. For a nonlinear increasing fee we simply use the full log product. All-prime head sizes and products bound these quantities after deletions. Apply (1) or this exact alternative through prime 43. [P8 raw-cap implementation](p8_weights.py) · [P12 head and propagation](p12_weights.py)

**One comparison for the entire log range.** Let \(W(t)=\prod_{3\le p<t}(1-g_p)\) over all odd primes. Use scaled coordinate \(s=.74130/[L W(p)]\) before \(p\), and \(\xi=\log m/L\). The coordinate jumps to \(sR_p\) even for a deleted prime. For \(p>43\),
\[
                    .9982\,\log p\le .74130/W(p).                \tag{2}
\]
The driver checks the finite part over the odd primes below \(10^6\). For larger \(p\), write \(e(t)=3t e^{-t/2}/(8\pi)\). Factoring \(W\) into the Mertens product and the finite twin-prime product gives
\[
 (1-e(\log v))C_*\le W(v)\log v
 \le (1+e(\log v))C_*/(1-1/(v-2)).
\]
The tail product bound follows by summing \((j-1)^{-2}\) over integers \(j\ge v\). The finite product through \(10^6\) bounds \(C_*\) from both sides. It gives \(C_*>.74130753\) and a lower bound \(.99834146\) for the ratio in (2) before comparison with .9982. In particular the final coordinate for cutoff \(N^v\) is at most \(v/(1-e(200v))\) for \(v=a,d\). [Lee–Nosal, Corollary 1.3](https://arxiv.org/html/2312.05628v4#S1) · [Finite checks](p12_checks.py)

The budget axis uses upper ticks \(i/8000\) through \(1/2\). On a scaled-coordinate slab \([s_0,s_1]\), \(s_1/s_0\le r=1+1/1024\). Shift the child index by \(j=\lceil8000s_1/.9982\rceil\). Starting at the highest index and working downwards, bound
\[
 U_{i,1}=rU_{i,0}+(r-1)A_{i+j,1},\qquad
 A_{i,1}=\min(1,rA_{i,0}+(r-1)U_{i+j,1}).                      \tag{3}
\]
These letters now denote **deviation bounds**. The code rounds each positive increment up on a \(2^{-38}\) grid with arbitrary-precision integers. For an individual head prime the child index instead uses \(\lceil8000\log p/L_{\min}\rceil\) and both children use the old prefix.

For a prime jump crossing slab boundaries, interpolate (3) within each slab with ratio \(s/s_0\) and its fixed right-endpoint child. These interpolants are nondecreasing and their endpoints are majorized by (3). Throughout the jump (2) puts the old prime child below the right-endpoint child for the current slab, both in modulus and in coordinate. Across successive subintervals the affine updates with a fixed old child compose by *multiplying* their ratios. For the lower update the cap at one also composes, since a capped nonnegative value stays capped under these increasing majorants. This dominates the single actual jump (1). The integer rounding can only increase the bounds. The driver separately checks a crossing and a single-prime update using exact rationals.

There is one moving input boundary. The end of the finite head occurs at \(s_H=X_H/L\), \(X_H=.74130/W(47)\). Sweep from \(X_H/468.438103\). At the start of each group of 24 coordinate slabs that can contain a head entry, let \(s_*\) bound their right ends and take \(\lambda=\max(200,X_H/s_*)\), rounded down when necessary. Insert the componentwise maximum of the existing envelope and a head bound valid for **all** \(\lambda\le L\le468.438103\). Moving an input to the earlier edge is safe by monotonicity. For a head fee at tick \(\xi\) the factor is \(e^{-(1/2-\xi)L}\) times a positive-coefficient polynomial in \(\xi L\), of degree \(n=1\) or 3. If \((1/2-\xi)\lambda\ge n\), the product decreases for every \(L\ge\lambda\). Otherwise the driver bounds the polynomial at the common global upper endpoint and the exponential at \(\lambda\). This constructs one ordinary envelope and one switched envelope over the full domain. The 2,472 and 3,079 slabs are in scaled **sieve-prime coordinate**. The driver makes one positivity comparison for \(L\).

## 2. Pointwise count and ordinary source

Use \(2\le v<N\), coprime to \(N\) and all odd head primes through 43. Give \(m'=N-v\) mass \(\Lambda(v)W_0(v/N)\), with \(W_0(t)=t(1-t)\) on \([0,1]\) and zero otherwise. The reference mass is \(M=N/6\). Sift \(m'\) below \(z\) and on survivors subtract half for each distinct prime divisor in \([z,y)\). The ordinary sum is a lower sift minus half a sum of upper sifts on the outer prime moduli \(q\). Odd primes dividing \(N\) cannot divide \(m'\).

Discard nonsquarefree complements at cost at most \((L/4)2N/z\), by summing \(N/j^2\) over \(j\ge z\). Also charge \((L/4)(y+1+L\sqrt N/\log2)\) for small \(v\), the unit complement, and proper prime-power summands. Each proper exponent costs at most \(\sqrt N\) roots. A surviving squarefree unwanted complement of positive weight has just one medium prime \(q\) and two large primes \(r,s\ge y\). Indeed \(y^3=N\), \(m'<N\), and \(a+3b>1\). The two orders of \(r,s\) pay the missing half by a subtraction of \(L/4\) times the ordered triple sum with weight \(W_0(qrs/N)\). For the original prime summand this follows from \(\log v\le L\) and \(W_0(1-t)=W_0(t)\). The remaining prime \(v>y>x\) passes the switched sieve. All elementary losses divided by \(\Theta\) decrease from \(L=200\) using \(U_N>.74130\).

**Ordinary progression fee.** For a primitive character of conductor \(f\), the Mellin kernel is \(N^s/[(s+1)(s+2)]\). The principal pole gives \(N/6\). The GRH zero contribution has absolute value at most \(\sqrt N(.26\log f+.5)\). For completeness use \(\alpha=1.93,\ \sigma=1/2+\alpha\). The zero ordinates pay at most \(1/(\alpha^2+\gamma^2)\) individually since \(\sqrt{(\gamma^2+9/4)(\gamma^2+25/4)}\ge\gamma^2+15/4\). The completed real logarithmic derivative at \(\sigma\) gives the resolvent sum. Use \(\psi(t)\le\log t\) and \(\sum_{n\ge1}(\log n)n^{-\sigma}\le(\sigma-1)^{-2}+(e\sigma)^{-1}\). For zeta its logarithmic derivative is negative and its two pole terms are \(1/\sigma+1/(\sigma-1)\). The driver checks both intercepts and \(1/(2\alpha)<.26\).

The residue at zero costs at most \(1/2\). On \(\Re s=-1/2\) the functional equation gives \(|L'/L|\le\log f+2\log(4+|\Im s|)+20\), by reflecting to \(3/2\) and shifting the left digamma argument once. Integration against the quadratic denominator costs at most \(2(\log f+40)N^{-1/2}\). Here \(\log f\le L/2+\log\prod_{p\in H}p<3L/4\). The common deletions and imprimitive extensions cost at most \(2L^2\) before division by \(\sqrt N\), since each removed prime-power chain has mass at most \(L/4\). These allowances total less than \(.01\sqrt N\). Thus the normalized empty-head fee is bounded by \(e^{\log m-L/2}6(.26\log m+.51)\); use the conductor of the actual character when folding the head. [Quadratic contour derivation](CODEX_ROUND2.md) · [Completed Dirichlet logarithmic derivative, §2](https://arxiv.org/pdf/1309.3595) · [Functional equation](https://dlmf.nist.gov/25.15)

Let \(D_0\) be the root downward deviation and \(U(u)\) the increasing outer-prime upward deviation at the next budget tick. The normalized ordinary lower bound is
\[
 \frac{V_N(z)L}{U_N}\left[1-D_0-\frac12
       \sum_{z\le q<y}\frac{1+U(\log q/L)}{q-1}\right],
 \quad V_N(t)=\prod_{3\le p<t,\ p\nmid N}(1-g_p).
\]
Including all medium primes overestimates the subtraction. Integrate the step function against \(du/u\) on \([a,b]\). Its superlevel sets are intervals, so add at most \(2e(aL)(1+U(b))\) by the reciprocal-prime discrepancy. Divide by \(1-e^{-aL}\) for the change from \(1/q\) to \(1/(q-1)\). The positive bracket then allows the single lower comparison
\[
 \frac{aL V_N(z)}{U_N}\ge(1-e(aL))(1-L/((z-1)\log2)).
\]
The last factor accounts for prime divisors of \(N\) above the cutoff. The corresponding upper comparison at the switched cutoff is \(dL V_N(x)/U_N\le(1+e(dL))/(1-1/(x-2))\). All allowances are bounded at 200.

## 3. Three broad prime windows

On log primes use trapezoids equal to one on \([aL,(1-2b)L]\) for \(q\) and on \([bL,(1-a-b)L]\) for each of \(r,s\). They rise across the preceding \(1/5\) and fall across the following 1. All triples needed in §2 lie on the plateaux. Form a nonnegative source of ordered triples with the product of these windows and \(W_0(qrs/N)\). Repeated factors are allowed. Write \(T\) for its unsifted total and take the fixed reference
\[
                         M=1.086\,N/(6L).
\]

**Positive mass.** Put \(l=a-(1/5)/200\), \(h=b-(1/5)/200\). Enlarge all the windows to exponents \(u\ge l,\ v,w\ge h\). The product kernel already vanishes beyond \(u+v+w=1\). In reciprocal-prime measures with atoms \(1/p\), the integrand is \(N t^2(1-t)\) for \(t=qrs/N\le1\), zero otherwise. In a single coordinate its superlevel sets are intervals and its height is at most \(4N/27\). Transfer the two large prime measures to \(dv/v,dw/w\) first. In units \(N/(6L)\) this costs at most
\[
 6L(4/27)\,4e(hL) m_qm_r,\qquad
 m_q=\log(1/l)+2e(lL),\quad m_r=\log(1/h)+2e(hL).
\]
Each transfer uses the two-endpoint discrepancy and bounds the other two masses separately. These allowances decrease on the assigned range.

The continuous convolution of the two large factors has density \(K(v)=2\log((v-h)/h)/v\) on \(v\ge2h\), extended by zero below. It increases up to \(1-l\), since \(\log((1-l-h)/h)<1\). At fixed \(u\), the normalized kernel remaining after the two transfers is
\[
 6\int_0^\infty (e^{-2t}-e^{-3t})K(1-u-t/L)\,dt .
\]
It is decreasing in \(u\) and at most \(K(1-l)\), so the first-factor transfer costs only \(2e(lL)K(1-l)\) in the same units. Since the exponential density has integral one with the factor 6, the final continuous upper bound is \(\int_l^{1-2h}K(1-u)\,du/u\). A left upper sum with 8,192 parts and exact logarithmic widths bounds it by 1.084746175. The combined transfer allowance is below 0.000490245. Thus \(T<M\) uniformly. [Arb mass calculation](p12_triples.py) · [Prime reciprocal estimate](https://arxiv.org/html/2312.05628v4#S1)

**Nonprincipal spectrum.** Let \(\chi\) be primitive nonprincipal of conductor \(f\), \(\nu=\log f\), and let \(h_0\) denote any one trapezoid. To bound \(\sum_p h_0(\log p)\chi(p)p^{-1/2-it}\), use the explicit formula with test function \(H(v)=h_0(v)/v\). If \([A,B]\) contains the support in log coordinates, set
\[
 I=\log(B/A),\qquad J=2(5+1)/A+5/A^2 .
\]
Then \(\int |H|\le I\) and \(\operatorname{TV}(H')\le J\). In the distributional second derivative the slope changes give at most \(2(5+1)/A\), the term with \(h_0'\) gives \(4/A^2\), and the last term gives \(1/A^2\). Hence \(|\widehat H(v)|\le\min(I,J/v^2)\le(I+J)/(1+v^2)\).

The completed logarithmic derivative at \(3/2+it\) under GRH gives
\[
 \sum_\gamma\frac1{1+(\gamma-t)^2}\le
            \tfrac12(\nu+\log(4+|t|))+6 .
\]
Indeed the absolute Euler series on that line is bounded by \(4+1/(1.5e)\), and Binet's integral gives \(\Re\psi(w)\le\log|w|+1/(12(\Re w)^2)\) with \(\Re w\ge3/4\). There are no principal pole terms for this character.

The compactly supported explicit formula gives a sum of transforms at the nontrivial zeros plus trivial-zero and prime-power corrections. One derivation integrates \(-L'/L(s,\chi)\int H(v)e^{(s-1/2-it)v}dv\) on a line right of one, then shifts to the left. Two integrations by parts, allowing the finite jumps of \(H'\), give quadratic ordinate decay. At heights avoiding zeros the horizontal boundaries vanish. On lines tending left between the trivial zeros the factor \(e^{A(\Re s-1/2)}\) dominates the polynomial in \(|\Re s|\) from those integrations and the logarithmic derivative bound from the functional equation. The trivial zeros cost at most \(I e^{-A/2}/(1-e^{-2A})\). Prime squares cost at most \((I+2e(A/2))/2\) by the prime reciprocal bound. Powers of order at least three cost at most \(2/[3(1-2^{-1/2})]\), using \(\sum_{n\ge2}n^{-3/2}\le2\). The factor \(1/k\) for the \(k\)-th powers comes from \(H(\log p^k)\log p\).

For a plateau \([l_0L,h_0'L]\), use \(A\ge 200l_0-1/5\) and \(B/A\le(200h_0'+1)/(200l_0-1/5)\). These estimates give prime-sum bounds \(c(\nu+\log(4+|t|)+19)\), with \(c=.98\) for \(q\) and \(c=.37\) for each large factor. Mellin inversion of \(W_0\) at \(1/2+it\) separates all three prime sums with **the same** nonprincipal character. The absolute kernel is at most \(1/(t^2+15/4)\). For \(|t|\le1\) use \(4/15\). For \(|t|>1\) use \(1/t^2\) and \(\log(4+|t|)\le\log5+\log|t|\). With \(c_0=\nu+19+\log5\), the resulting triple discrepancy is at most
\[
 \sqrt N\,\frac{.98(.37)^2}{\pi}
 \left(\tfrac{19}{15}c_0^3+3c_0^2+6c_0+6\right)
   < .055\sqrt N(\nu+22)^3 .
\]
The driver checks this last inequality coefficient by coefficient for \(\nu\ge0\). Division by \(M\) gives the empty-head price \(143(\nu+22)^3e^{-L/2}\) before the outer factor \(\varphi(m)\). [Three-window checks](p12_triples.py) · [Primitive Dirichlet functional equation](https://dlmf.nist.gov/25.15) · [Digamma integral](https://dlmf.nist.gov/5.9)

## 4. Completing unit residues and closing the bound

For a triple product \(n=qrs\) and an eligible sieve prime \(p<x\), keep \(n\bmod p\) when it is a unit. When \(p\mid n\), split the atom equally over the \(p-1\) unit residues, independently in each missing coordinate. This is a finite deterministic average. An actual survivor of the congruence sieve retains at least the fraction
\[
              \left(1-1/(e^{aL-1/5}-1)\right)^3
\]
of its mass because only the distinct prime factors of its own product could introduce a new hit of the class \(N\bmod p\). Each factor lies on one of the three windows. Add the nonnegative mass \(M-T\) distributed uniformly on all unit coordinates. This gives the padded measure total exactly \(M\), with survival mass at least the indicated fraction of the original surviving mass.

For a nonprincipal local character the average at a missing coordinate is zero. The local principal character is identically one on the completed coordinates. Consequently each nonconstant Fourier coefficient of the measure is precisely the original three-window sum for the **primitive** character on its conductor. The uniform padding contributes zero to this coefficient. In particular there is no imprimitive prime deletion to estimate in the switched calculation. Fourier expansion now gives the reference \(M V_P/\varphi(m)\) and the fee of §3. The same deterministic P8 head and recurrence (1)–(3) apply.

Put \(U_S\) for the switched root upward deviation. Its charge in units \(\Theta\) is at most
\[
 \frac{1.086}{4d}(1+U_S)
 \frac{1+e(200d)}{1-1/(e^{200d}-2)}
 \left(1-\frac1{e^{200a-1/5}-1}\right)^{-3}.
\]
The outward root bounds are \(D_0=278637908/2^{38}\) and \(U_S=120391711377/2^{38}\). The ordinary medium half-charge is below 0.781238571. Together with §2 these give the single row at the top.

## Reproduction and scope

Run from the target folder with the project's interpreter. The first command verifies both numerical axes, the finite prime-coordinate bound, the P8 head signs and mass identities, the contour and transfer constants, and a strict positive result on the whole closed interval.

~~~sh
set -o pipefail
nice -n 10 ../../.venv/bin/python -B p12_certificate.py | tail -7
rg '  (CODEX_P12\.md|p12_[^ ]+\.py|p8_weights\.py)$' SHA256SUMS_codex.txt | shasum -a 256 -c -
~~~

The driver ran locally with python-flint 0.9.0, 160-bit Arb for real enclosures, exact fractions for finite model masses and arbitrary-precision integers for directed updates. macOS denied the priority adjustment of the requested nice launcher. The driver measured inherited niceness 5. The only earlier project code imported is our [p8_weights.py](p8_weights.py), SHA-256 `36af849695e995375c335171794b8a12ab21fc8115feb1bd316f17bfa2b0aeac`. All other driver imports are P12 files, python-flint or the standard library. [Certificate](p12_certificate.py) · [Tagged python-flint interval implementation](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

The construction retains the classical Chen half-weight, quadratic smoothing, character orthogonality and the raw upper/lower P8 children. It combines state-dependent stopping, a shared comparison over moving head-entry coordinates, and three smoothed prime sums with unit-residue completion. The P7 inequality, averaged public Rosser weights and public cell data are outside its dependency chain. This is a local conditional certificate for the assigned interval. Publication priority and external review have not been established.
