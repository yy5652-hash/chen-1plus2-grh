> **Superseded (29 November 2026).** This working report is kept for the record. Use [`paper/main.pdf`](../paper/main.pdf) instead. An external AI-assisted referee found problems in the written argument, all corrected in the paper without changing any constant:
> - The global tangent bound H(t) ≤ H(1) + (t−1)H′(1) is **false** below t = 1. See Lemma 5.1 of the paper for the repair.
> - The mass-comparison hypothesis must use the actual coordinate W(x) log x / W(p). See Proposition 3.3 and Lemma 3.4.
> - The adaptive certificate needs the general slab-domination proof. See Lemma A.1.
> - Some quoted ranges were too wide. See Lemmas 2.2 and 2.5.

PARTIAL — independent deterministic-weight proof under Dirichlet GRH.  
Every even N with log N ≥ 468.438103 is a prime plus either a prime or a product of two distinct primes. This lowers P6’s threshold by 359.035618.  
This proof still leaves 42.83 ≤ log N < 468.438103 uncovered. Parameter optimality and independent referee review remain open.

## Result

The short version already beats 827.47. A deterministic sieve on the **actual integer moduli**, the elementary count of odd moduli, and one conductor estimate give \(L=\log N\ge735\). Keeping track of smooth moduli and the boundary of the triple integral gives \(L\ge475\) with the same single conductor estimate. A sharper published estimate for individual characters on \(L\le640\) gives the stated endpoint. All three use the same six decimal parameters.

| Version | Certified half-line | Local numerical evidence |
|---|---:|---:|
| Odd modulus count and a first-order upper bound on the triple mass | \(L\ge735\) | margin at 735 \(>0.00001125\) |
| Smooth modulus count and boundary correction | \(L\ge475\) | margin at 475 \(>0.0014486\) |
| Both refinements, with Lee's character bound below 640 | \(L\ge468.438103\) | margin at 468.438103 \(>8.49\cdot10^{-10}\), margin at 640 \(>0.05749\) |

The public proof supplies the context and comparison threshold. The argument below uses no public weights, certificate cells or public numerical output. It retains the classical Chen half-weight, the dimension-one linear-sieve functions and P6's choice to put a large prime in the character sum. The replacement is the finite recursion in §1, including its initial four-prime calculation. Two other changes matter numerically: differencing two triangular prime weights removes the Mellin pole at zero, and the first derivative of a triple convolution accounts for the loss at its product boundary. The checked root is for the displayed scalar inequality with its fixed parameters. [P6](CODEX_P6.md) · [Public proof, §3](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf)

## 1. A finite sieve that chooses its lower polynomial by its mass

List the eligible odd primes below a cutoff \(x\) in increasing order. A Boolean variable \(I_p\) records divisibility by \(p\). For the model expectation \(\mathbb E\), the \(I_p\) are independent with means \(g_p=1/(p-1)\). Write \(J=\prod_p(1-I_p)\) and \(V=\mathbb EJ\). In the application primes dividing \(N\) are ineligible. For an integer modulus cap \(D\ge1\) construct upper and lower polynomials \(U(D),A(D)\). Both are 1 on an empty list. Write “old” for the prefix before the last prime \(p\).

* If \(p>D\), return \(U_{\rm old}(D),0\).
* Otherwise put \(d=\lfloor D/p\rfloor\) and return
\[
 U=U_{\rm old}(D)-I_p A_{\rm old}(d),\qquad
 B=A_{\rm old}(D)-I_p U_{\rm old}(d).
\]
  The lower polynomial is \(B\) when \(\mathbb EB>0\) and zero otherwise. The choice is made once for the model, before evaluating the polynomial on any integer.

For \(I_p=0\) the old bounds apply. For \(I_p=1\) the two occurrences of the old *true indicator* cancel. This proves \(A\le J\le U\) for every Boolean input. The two branches have disjoint monomials, with or without \(p\). Induction therefore gives coefficients in \(\{-1,0,1\}\), supported on squarefree \(d\le D\), and \(\mathbb EA\ge0\). At cap 13 the lower polynomial for \(3,5,7,11,13\) is zero. With 3 deleted it retains \(1-I_5-I_7-I_{11}-I_{13}\). There are no random labels or fixed parity-prefix rejection tests in the rule.

**Mass comparison.** Let \(F,f\) denote the classical dimension-one functions, with \(F\) decreasing, \(f\) increasing, \(F\ge1\ge f\) for \(s\ge1\), \(F(s)=2e^\gamma/s\) for \(1\le s\le3\), and \(f(s)=0\) for \(s\le2\). The delay equations are \((sF)'=f(s-1)\) for \(s>1\) and \((sf)'=F(s-1)\) for \(s>2\). Write \(W(p)=\prod_{3\le q<p}(1-1/(q-1))\) over **all** odd primes. The comparison coordinate immediately before \(p\) is
\[
 X=\frac{W(x)\log x}{W(p)},\qquad X'=\frac{X}{1-1/(p-1)} .
\]
This is the left endpoint \(J_p\) of the prime-label interval in the public comparison. Here \(X\) is used only to prove an inequality for weights already defined on actual integer moduli. Set \(k=.99978,\ \beta=1.542,\ T=kB+\beta\) for a real logarithmic budget \(B\ge0\); the cap is \(\lfloor e^B\rfloor\). At the end of each prefix with coordinate \(X\) we claim
\[
 \mathbb E U/V\le F(T/X)\quad(T\ge X),\qquad
 \mathbb E A/V\ge f(T/X).
 \tag{1}
\]
The final coordinate is \(\log x\). [Linear-sieve functions and delay equations](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/) · [Friedlander–Iwaniec, *Opera de Cribro*, Ch. 11](https://doi.org/10.1090/coll/057)

Here is the entire induction after \(p=11\). We establish below that \(k\log p\le X\) for every subsequent prime and \(\beta<X\). Deleting a prime keeps both normalized masses fixed while increasing \(X\), which preserves (1). At an eligible prime, the change in the upper comparison is governed by
\[
 F(T/X)-\frac X{X'}F(T/X')=
 X\int_X^{X'} f(T/u-1)\frac{du}{u^2}
 \ \le\ g_p f\big((T-k\log p)/X\big)
 \quad(T\ge X').
 \tag{2}
\]
The inequality follows from monotonicity and \(X\int_X^{X'}du/u^2=g_p\). This is precisely the mass available in the subtracted lower child when \(B\ge\log p\). For the lower comparison, exchange \(F,f\) in (2), reverse the inequality and take \(T>2X'\); the shifted child has \(T-k\log p\ge X\). Clipping can only increase the candidate lower mass. At \(T\le2X'\) its nonnegative mass suffices. If \(B<\log p\), then \(T<2X\); the upper integral in (2) vanishes where the upper comparison is required, and the new lower comparison is zero. This proves (1).

**Starting (1) and bounding the coordinate.** Throughout the certificate \(x=z=N^a\) or \(y=N^b\), \(L\ge467\), and \(\epsilon=9\cdot10^{-8},\,u_0=.74130\). Put
\[
 C_*=2e^{-\gamma}\prod_{p>2}(1-(p-1)^{-2}),\qquad
 U_N=C_*\prod_{\substack{p\mid N\\p>2}}\frac{p-1}{p-2}.
\]
Lee–Nosal's RH bounds for the prime reciprocal sum and both Mertens products have error \(e(t)=3t e^{-t/2}/(8\pi)\) at \(e^t\), relative for the products. Either one-sided prime endpoint is allowed by limits. Factor \(W(x)\) as twice the usual Mertens product times the finite twin-prime product. Its missing latter tail is at least \(1-1/(x-2)\), by summing \((j-1)^{-2}\). The divisors of \(N\) beyond \(x\) give an additional lower factor at least \(1-L/((x-1)\log2)\). These observations and the endpoint comparisons in the script give
\[
 W(x)\log x\ge (1-\epsilon)C_*>u_0,\qquad
 1-\epsilon < V_N(x)\log x/U_N <1+\epsilon .
 \tag{3}
\]
For \(p\ge10^8\), (3) and the inverse Mertens product give \(X/\log p\ge(1-\epsilon)(1-e(\log 10^8))(1-1/(10^8-2))>.9997800193\). Below \(10^8\) the new segmented prime enumeration verifies \(u_0/W(p)>k\log p\) for \(13\le p<10^8\) and the claimed numerical lower bound for \(C_*(1-\epsilon)\). [Lee–Nosal, Corollary 1.3, (4)–(7)](https://arxiv.org/html/2312.05628v4#S1)

For the head \(3,5,7,11\), take \(X_0=u_0/W(13)>2.6357>\beta\). Test all 16 eligible subsets with rational model masses. Between consecutive subset products \(m<m'\) the polynomial is constant. The hardest limit for both tests is \(s=(k\log m'+\beta)/X_0\). Here \(s<4\); use \(F(s)\ge2e^\gamma/s\) when \(s\ge1\), and \(f(s)=2e^\gamma\log(s-1)/s\) when \(s>2\). Once the cap reaches the full subset product, both polynomials are exact. These are 65 finite intervals in **head modulus**, once for all \(N\). The program also checks both pointwise signs for every head divisibility pattern and independently recomputes each mass from its coefficients. This establishes (1) at the true coordinate, which is at least \(X_0\). [Head and prime-product certificate](p8_weights.py)

## 2. The weighted count and its ordinary sieve

All decimals in the proof are exact parameters:
\[
 a=.092096,\ b=.307217,\ c=1-2b,\quad
 (t_1,t_2,t_3)=(.481080,.479382,.460291),\quad \ell=.001582.
\]
Set \(H_i=\exp((t_iL-\beta)/k)\), \(h_i=H_i/\sqrt N\). For \(2\le v<N,\ (v,N)=1\), give \(m=N-v\) mass \(\Lambda(v)w(v)/L\) with
\[
 w(v)=(1-v/N)_+-(1-v/\sqrt N)_+,\qquad
 X_A=(N-\sqrt N)/(2L),\qquad \Theta=U_N N/(2L^2).
\]
Each mass lies in \([0,1]\). On a survivor at \(z\) take \(1-\tfrac12\#\{q\mid m:z\le q<y,\ q\text{ prime}\}\). Nonsquarefree survivors cost at most \(2N/z\), from \(\sum_{j\ge z}N/j^2\). Charge \(y+1\) for \(v<y\) and \(m=1\), and at most \(\sqrt N L/\log2\) proper prime powers \(v\) by counting each exponent separately. A remaining squarefree unwanted complement of positive weight has at most one medium prime and exactly three factors: \(a+3b>1\) excludes four factors.

Write these triples as \(qrs\), \(r,s\ge y\). Give \(q\) coefficient \(\rho=1\) on \([z,y)\), \(2/3\) on \([y,N^c]\). Subtract a quarter of the ordered triple sieve on \(N-qrs\) at \(y\), with weight \(qrs/N\). For one medium prime, two orders deduct \(1/2\); with three large primes, six deduct one. The switched weight majorizes the original \((\log v/L)w(v)\le1-v/N=qrs/N\) when \(v\) is prime. Allowing repeated factors enlarges this nonnegative upper count. Thus the normalized lower bound obtained below bounds \(C(N)/\Theta\), where \(C(N)\) counts the required prime representations. [Halberstam, *A proof of Chen's theorem*, §1](https://www.numdam.org/article/AST_1975__24-25__281_0.pdf)

For the first sift use the lower polynomial at \(H_1\); for the medium prime \(q\) use the upper one at \(H_2/q\). The residual comparison parameter in the latter is at least \((t_2-ku)/a\), \(u=\log q/L\). Put \(t=t_2+(1-k)a\), so \(t_2-ku\ge t-u\). In units \(\Theta\), the ordinary main term is at least \((1-e^{-L/2})O\). With \(G=e^\gamma\), define
\[
 I_j(s)=\int_0^{s-4}\frac{\log(1+x)}{2+x}
 \left(\log\frac{s-1}{3+x}+j\log(s-3-x)\right)dx .
\]
Then
\[
 O=(1-\epsilon)\left[
 \frac{2G}{t_1}\{\log(t_1/a-1)+I_0(t_1/a)\}
 -\frac{G}{(1-\epsilon)t}
 \left\{\log\frac{(t/a-1)b}{t-b}+I_1(t/a)+\frac{2\epsilon t}{t-b}\right\}\right].
 \tag{4}
\]
Indeed before prime summation the two normalized linear-sieve factors are \(f(t_1/a)/a\) and \((2a)^{-1}\sum_q F((t-u)/a)/(q-1)\). Replace \(1/(q-1)\) by \(1/((1-\epsilon)q)\). The increasing upper weight on \([a,b]\) has reciprocal-sum discrepancy at most \(2\epsilon F((t-b)/a)\), by integration over its superlevel intervals. Integrating \((sf)'=F(s-1)\) gives the first term. For the second use \(r=(t-u)/a\), \(s=t/a\), and \(s/[r(s-r)]=1/r+1/(s-r)\). On \(r>3\), the correction to \(rF(r)/(2G)\) is \(\int_0^{r-3}\log(1+x)/(2+x)\,dx\). Interchanging these integrals produces the two logarithms in \(I_1\). Here \(4<t_1/a,t/a<6\) and \(1<(t-b)/a<3\). The positive difference allows (3) to be applied once.

## 3. The ordinary progression error

**Smoothed GRH estimate.** For odd \(d\le H_i\) coprime to \(N\), the mass in \(v\equiv N\bmod d\) differs from \(X_A/\varphi(d)\) by at most \(\sqrt N\,Q_i(L)\), where
\[
 Q_i(L)=\left(\frac{t_i}{k\sqrt3}+\frac8L\right)(1+e^{-L/4})
                 +(4L+10)e^{-L/2}.
 \tag{5}
\]
Here is a derivation including the principal character. For a primitive character of conductor \(f_0\), integrate \(-L'/L_\chi(s)\) against \((N^s-N^{s/2})/[s(s+1)]\) on a vertical line right of 1, with the usual \(1/(2\pi i)\). Mellin inversion gives \(\sum\Lambda(v)\chi(v)w(v)\). Shift to \(\Re s=-1/2\). The principal pole contributes \((N-\sqrt N)/2\). The kernel is regular at zero: a possible trivial zero there costs at most \(L/2\). Nontrivial zeros on GRH contribute in absolute value at most \((\sqrt N+N^{1/4})Z_\chi\).

For \(\alpha=\sqrt3/2,\ \sigma=1/2+\alpha\),
\[
 Z_\chi=\sum_\rho\frac1{|\rho(\rho+1)|}
 \le\alpha^{-1}\sum_\rho\Re\frac1{\sigma-\rho}
 \le\frac{\log f_0}{\sqrt3}+8 .
\]
The first inequality squares to \((v^2+1/4)(v^2+9/4)\ge(v^2+3/4)^2\) at ordinate \(v\). The real Hadamard identity for the completed primitive \(L\)-function gives the sum as \(\tfrac12\log(f_0/\pi)+\tfrac12\psi((\sigma+\kappa)/2)+\Re L'_\chi/L_\chi(\sigma)+\delta_\chi(1/\sigma+1/(\sigma-1))\), with parity \(\kappa\) and principal indicator \(\delta_\chi\). Use \(\psi(x)\le\log x\) and \(|L'_\chi/L_\chi|\le-\zeta'/\zeta(\sigma)\). The numerator \(\sum_{n\ge1}\log n/n^\sigma\) is at most its integral plus its maximum, \(1/(\sigma-1)^2+1/(e\sigma)\), by unimodality. The denominator \(\zeta(\sigma)\ge1/(\sigma-1)\). These give the constant 8 even with the principal pole terms.

On the new line the functional equation gives \(|L'_\chi/L_\chi|\le\log f_0+2\log(4+|v|)+20\). For detail, the reflected Euler series at \(3/2\) is bounded by \(4+1/(1.5e)\). Shift the left digamma argument by one, at cost at most 4. Both resulting real parts are at least \(3/4\). The integral formula for \(\psi\) gives \(|\psi(w)-\log w|\le1/(2\Re w)+1/(12(\Re w)^2)\), using \(0\le\frac12-\frac1t+\frac1{e^t-1}\le t/12\). Since \(|s(s+1)|=v^2+1/4\), the line costs at most \(2N^{-1/4}(\log f_0+25)\); use \(\int_1^\infty(\log v)/v^2\,dv=1\). The horizontal integrals vanish along heights avoiding zero ordinates by the standard local logarithmic-derivative bound \(O(\log^2(f_0(2+|v|)))\) and the quadratic denominator. This also follows by taking the difference of the two integrated explicit formulas. [Functional equation](https://dlmf.nist.gov/25.15) · [Digamma integral](https://dlmf.nist.gov/5.9) · [Lee, §4.1, integrated explicit formula](https://arxiv.org/pdf/2301.13457#page=15) · [Lamzouri–Li–Soundararajan, §2, completed logarithmic derivative](https://arxiv.org/pdf/1309.3595)

Extend each primitive character to the progression modulus and remove \(v\) with \((v,N)>1\). At most \(\log(dN)/\log2\) prime-power chains are lost, each of unnormalized mass at most \(L\). Orthogonality averages at most \(\varphi(d)\) errors with denominator \(\varphi(d)\), and \(\log d\le t_iL/k<L/2\). These bounds, after dividing by \(L\), imply (5); they also cover \(d=1\).

**Counting supported moduli.** Write \(\Psi(X,z)\) for the number of odd squarefree \(m\le X\) with all prime factors \(<z\). Put \(T=a\cdot467,\ n=512\). The fixed table \(D_j\) bounds \(\Psi(X,z)/X\) for \(X\ge z^{j/n}\), uniformly in \(\log z\ge T\); set \(D_j=1\) for \(j\le0\). Compute each increasing index by taking the smallest of \(D_{j-1}\), the following elementary residue bounds, and (6). For the first \(h=0,2,4,6,10\) odd primes, use
\[
 \tfrac12\prod_p(1-p^{-2})+2^{h-1}e^{-jT/n}.
\]
Inclusion–exclusion on prime squares proves this since the odd count up to any real \(x\ge0\) differs from \(x/2\) by at most \(1/2\).

For \(s=j/n,\ d=\lceil 6n/T\rceil\), the remaining candidate is
\[
 \frac1s\left\{\frac1n\sum_{i=1}^{n}D_{j-i}
       +\frac{.37D_{j-n}+D_{j-d}+e^{-6}}{T}\right\}.
 \tag{6}
\]
To see this, sum \(\log X=\log m+\log(X/m)\) over the counted integers. The first sum is at most \(\sum_{p<z}\log p\,\Psi(X/p,z)\); the second is \(\int_1^X\Psi(v,z)\,dv/v\). Splitting this integral at \(Xe^{-6}\) gives at most \(X(e^{-6}+D_{j-d})\). For the first sum use
\[
 \sum_{w\le p<z}\frac{\log p}{p}\le\log(z/w)+.37\qquad(1\le w\le z).
\]
For \(w\ge44\) this follows from Lee–Nosal (4): the error at \(z\) is \(<.001\), and \(3t^2e^{-t/2}/(8\pi)<.26\) for all \(t\ge0\). Below 44 the largest possible excess of \(\sum_{w\le p<44}\log p/p-\log(44/w)\) is \(<.108\), checked at the prime endpoints and at 44. On the \(i\)-th interval of exponent width \(1/n\), use \(D_{j-i}\) for the cofactor. The step function is increasing as a function of the prime exponent. Integrating its superlevel intervals against the tail bound gives the sum in (6) and the error \(.37D_{j-n}\). Divide by \(X\log X\). The code stores outward upper endpoints and preserves their monotonicity.

Write \(D(s)=D_{\max(0,\lfloor ns\rfloor)}\) and \(r_i=(t_i-\beta/467)/k\). Set \(d_1=D(r_1/a)\) and
\[
 d_2=\sum_{[u,v]}(\log(v/u)+2\epsilon)\,D((r_2-v)/a),
\]
using 512 equal parts of \([a,b]\). Indeed \(H_2/q\ge z^{(r_2-v)/a}\) on that part, and \(\sum 1/q\le\log(v/u)+2\epsilon\). These partitions are independent of \(N\). With the coefficient bound from §1 the ordinary error in units \(\Theta\) is
\[
 E_A=\frac{2L^2}{u_0}\{Q_1d_1h_1+\tfrac12 Q_2 d_2 h_2\}.
 \tag{7}
\]
The short version simply takes \(d_1=.500001,\ d_2=.500001(\log(b/a)+2\epsilon)\) since all the cofactor count arguments exceed \(10^6\). [Smooth modulus table](p8_density.py)

## 4. The switched principal term

Write \(n=qr\). Partition \(zy\le n<N/y\) into adjacent blocks \([V,X)\) with \(X=e^\ell V\), retaining the full last block. In each take independent primes \(y\le s\le Y=N/V\). There are at most \(B_L=1+(1-a-2b)L/\ell\) blocks, \(W=XY=e^\ell N\), and all triples satisfy \(qrs\le e^\ell N\). Apply the upper polynomial (1) at cap \(H_3\) and cutoff \(y\) to \(N-ns\). Its model factor is at most \(V_N(y)F(t_3/b)\le U_N(1+\epsilon)2G/(t_3L)\).

Put \(D=1+\ell/L,\ D_*=1+\ell/467\) and use prime exponents \((u,v,w)\). Let \(\mu\) be the atomic measure giving mass \(1/p\) at \(\log p/L\). The switched weight \(qrs/N\) turns the raw triple mass into a reciprocal-measure integral with integrand \(N^{-1}e^{2L(u+v+w)}\) on \(u+v+w\le D\). For an upper bound enlarge to that whole simplex with \(a\le u\le c,\ b\le v,w\le1\). Replace all three \(\mu\)'s by \(du/u,dv/v,dw/w\). In any one coordinate the integrand is increasing up to the cutoff; its positive superlevel sets are intervals. In \(u\), write \(\rho=\tfrac23+\tfrac13{\bf1}_{u<b}\) on \([a,c]\). Thus each replacement costs at most twice the appropriate reciprocal-prime error times \(Ne^{2\ell}\) and the other two total masses. In particular the total cost is at most
\[
 2Ne^{2\ell}\{e(aL)m_r^2+2e(bL)m_rm_q\},
 \quad m_r=\log(1/b)+2\epsilon,\quad m_q=\log(c/a)+2\epsilon .
\]

At \(t=u+v+w\) the continuous angular density, taken as zero if the integral is empty, is
\[
 H(t)=2\int_a^{\min(c,t-2b)}\frac{\rho(u)}u\,g(t-u)\,du,\qquad
 g(x)=\frac{\log((x-b)/b)}{x}.
\]
This follows by integrating \(1/[v(t-u-v)]\) from \(b\) to \(t-u-b\). On \(2b\le x\le D_*-a\), \(g(2b)=0,\ g'>0,\ g''<0\): differentiate and use \(\log((x-b)/b)<1\). Define \(H'(1)\) and \(H'(D_*)\) by the same integral with \(g'\). For \(1\le t\le D\), \(H(t)\le H(1)+(t-1)H'(1)\). For every \(t\le D\),
\[
 H'(t)\ge H'(D_*)-J(D-t),\qquad J=\frac1{ab^2}.
\]
Indeed each retained derivative integrand is at least its value at \(D_*\). The missing \(u\)-interval has length at most \(D-t\), with integrand at most \(2g'(2b)/a=J\). Below the support the same inequality holds. Integrating \(N^{-1}e^{2Lt}H(t)\) by parts therefore gives at most
\[
 \frac{Ne^{2\ell}}{2L}
 \left[H(1)+\frac{\ell H'(1)-H'(D_*)/2}{L}+\frac{J}{4L^2}\right].
\]
Write \(M=H(1)+4\cdot467[e(467a)m_r^2+2e(467b)m_rm_q]\) and \(S=\ell H'(1)-H'(D_*)/2+J/(4\cdot467)\). The factors \(Le(aL),Le(bL)\) decrease. Restoring the sieve factor, the quarter and \(\Theta\), the principal charge is
\[
 E_P(L)=\frac{G(1+\epsilon)e^{2\ell}}{2t_3}\big(M+S/L\big).
 \tag{8}
\]
The short version uses \(H(t)\le H(D)\) under the integral and takes \(S=\ell\log(c/a)/b^2\). The full version has \(S<-2.61283\); retaining its sign matters.

## 5. Character error for the same rectangles

In one block put \(b_n=\sum_{qr=n}\rho(q)\) subject to the factor cutoffs. When one factor is medium its order is forced; otherwise two orders of weight \(2/3\) are possible. Thus \(b_n\le4/3\). Take columns \(A_n=(3/4)b_n n/X\) and \(B_s=s/Y\) on the selected primes. Both are in \([0,1]\); their product is the desired weight divided by \((4/3)e^\ell\). The following norm bounds hold with \(L_b=467,\ T_y=bL_b\):
\[
\begin{split}
 \sum A_n^2\le\sum A_n&\le\sigma\ell X/L,&
 \sigma&=\tfrac34\{\log(b/a)+\tfrac23\log(c/b)+2\epsilon\}
 \left\{\frac1{b-\ell/L_b}
       +\frac{L_b^2e^{-T_y/2}}{4\pi\ell}
       +\frac{2L_b e^{-T_y}}{\ell}\right\},\\
 \sum B_s^2&\le\nu Y/L,&
 \nu&=\frac1{3b}+\frac{L_b^2 e^{-T_y/2}}{4\pi}+2L_b e^{-T_y}.
\end{split}
\tag{9}
\]
For each \(q\), count \(r\) between \((X/q)e^{-\ell}\) and \(X/q\), intersected with \(r\ge y\). Bound by the logarithmic integral of the interval plus two Schoenfeld errors and endpoint allowances. The length is at most \(\ell X/q\); sum with the weighted prime reciprocal bound in braces. For \(B_s^2\), integrate \((v/Y)^2\,dv/\log v\) from \(y\) to \(Y\), giving at most \(Y/(3bL)\). The increasing weight contributes at most two errors \(\sqrt Y\log Y/(8\pi)+1\) by integration over superlevel intervals. All endpoint inequalities here use \(Y\ge y,\ \log Y\le L\). [Schoenfeld's RH prime-count bound, as quoted in BS, Lemma 1](https://arxiv.org/pdf/2211.08844#page=2)

For each supported odd squarefree \(d\) the congruence \(ns\equiv N\bmod d\) selects units. Center first at the coprime column totals divided by \(\varphi(d)\). Orthogonality leaves nonprincipal characters. Write \(d=rm\), \(r>1\) the primitive conductor, \((r,m)=1\), and put both columns equal to zero on nonunits modulo \(m\). The outer weights are \(1/\varphi(m),1/\varphi(r)\). Drop the sieve signs using \(|\lambda_d|\le1\). The two sums needed, for \(H=H_3\), are
\[
 \sum_{m\le H}\frac{\mu^2(m)}{\varphi(m)}\le1.1\log H\le .55L,\qquad
 \sum_{m\ {\rm odd}}\frac{\mu^2(m)}{m\varphi(m)}<1.32 .
\]
The first uses \(H>10^9\). For the second, multiply \(1+1/(p(p-1))\) for odd primes through 47 and bound the remaining product by \(e^{1/47}\). Returning to the unrestricted center costs at most \(2W\omega(d)/(z\varphi(d))\) per eligible \(d\): every prime causing a column deletion is at least \(z\) and the number of its multiples is bounded by \(X/p\) or \(Y/p\). Summing is covered by \(4WL^2e^{-aL}\). [BS, Lemma 5 and the character decomposition in §4](https://arxiv.org/pdf/2211.08844#page=3)

**Large conductors.** Put \(R_0=\eta Y^{1/j},\ \eta=1/4\), with \(j=4\) or 6 below. At fixed \(m\), let \(P_r=\sum_{\chi\bmod r}^*|\sum A_n\chi(n)|\,|\sum B_s\chi(s)|\), using the restricted columns. Cauchy–Schwarz and the multiplicative large sieve yield
\[
 \sum_{r\le t}\frac r{\varphi(r)}P_r
 \le\frac{\sqrt{\sigma\nu\ell W}}{L}\sqrt{(X+t^2)(Y+t^2)}.
\]
Partial summation against \(1/t\) from \(R_0\) to \(H/m\) bounds \(\sum_{r>R_0} P_r/\varphi(r)\), with \(r\le H/m\), by the same prefactor times
\[
 2H/m+(\sqrt X+\sqrt Y)(1+\log(H/(mR_0)))+\sqrt W/R_0
\]
when \(H/m\ge R_0\). Expand the upper bound \((t+\sqrt X)(t+\sqrt Y)\) before integrating to obtain the three terms. Divide by \(W\), sum over \(m\), and use \(X,Y\ge y,\ \sqrt W\ge\sqrt N\). With \(R=\sqrt{\sigma\nu\ell}\), the result per block is at most
\[
 \frac R L[2.64h_3+1.10 L(1+L/2)e^{-bL/2}]
 \ +\ .55R\eta^{-1}Y^{-1/j}.
 \tag{10}
\]
This partial summation uses the entire conductor range in one inequality. [Montgomery–Vaughan, *Multiplicative Number Theory II*, §19.3](https://personal.science.psu.edu/rcv4/571s25/montgomery-vaughanII.pdf#page=184)

**Small conductors.** With \(j=4\) and \(467\le L\le640\), one has \(r\le R_0\le e^{100}<y\). For any \(x\in[y,Y]\), Lee's GRH estimate for a nonprincipal character, at the *fixed* \(x_0=e^{100}\), gives \(|\vartheta(x,\chi)|<.25\sqrt x\log^2x\). Indeed \(\log r\le\log x\); use the row \((\Omega_0,\Omega_1,\Omega_2)=(2.67049,\,2.16984\cdot10^{-18},\,\text{negative})\) and the \(1.44270\) prime-power allowance. Partial summation against the increasing \(x/(Y\log x)\), with both endpoints, gives at most \(.5\sqrt Y\log Y\) for the unfiltered prime column, with a possible endpoint allowance of one. Deleting primes dividing \(m\) costs at most \(L/\log2\). Thus \(|\sum B_s\chi(s)|\le\sqrt Y L\). The conductor denominator pays for at most \(\varphi(r)\) characters, and there are at most \(R_0\) conductors. From (9), the small-conductor charge per \(W\) is at most \(.55\sigma\ell L\eta\,Y^{-1/4}\). [Lee, Corollary 4.4 and Table 5](https://arxiv.org/pdf/2301.13457#page=16)

With \(j=6\), valid on the whole half-line \(L\ge467\), \(r^2\le Y^{1/3}\le N^{(1-a-b)/3}<y\). The BS class bound at both endpoints of any \([v,Y]\subset[y,Y]\), summed against a nonprincipal character, gives at most \(2\varphi(r)\sqrt Y L\) for its prime sum. Its principal terms cancel, the positive error coefficient is \(<.64\), and \(1.28\sqrt Y L+2<2\sqrt Y L\). Integrate these tail sums to handle the increasing weight \(s/Y\); then delete at most \(L/\log2\) primes dividing \(m\). Sum \(2\varphi(r)\) trivially by \(2R_0^2\). The charge per \(W\) is at most \(.55(2.001)\sigma\ell L\eta^2Y^{-1/6}\); the extra .001 covers \(Y^{-5/6}\eta/\log2\) after the division by \(W\). [BS, Lemma 3, with its displayed positive terms evaluated in the certificate](https://arxiv.org/pdf/2211.08844#page=3)

The \(Y\)'s form a geometric progression with ratio \(e^{-\ell}\) and last value at least \(y\). Hence \(\sum Y^{-1/j}\le e^{-bL/j}/(1-e^{-\ell/j})\). Define
\[
 \begin{split}
 P_L&=\frac R L[2.64h_3+1.10L(1+L/2)e^{-bL/2}]+4L^2e^{-aL},\\
 T_4&=.55(\sigma\ell L\eta+R/\eta),\qquad
 T_6=.55(2.001\sigma\ell L\eta^2+R/\eta),\\
 E_{S,j}&=\frac{2L^2 e^{2\ell}}{3u_0}
 \left[B_L P_L+T_j\,\frac{e^{-bL/j}}{1-e^{-\ell/j}}\right].
 \end{split}
 \tag{11}
\]
The prefactor restores \(W=e^\ell N\), the factor \((4/3)e^\ell\) in the columns, the quarter, and \(1/\Theta\). It applies to every rectangle, including the last enlarged one.

## 6. Endpoint and reproduction

Combining the pointwise count with (4), (7), (8), and (11) gives \(C(N)/\Theta\ge K_j(L)\), where
\[
 \boxed{K_j(L)=(1-e^{-L/2})O-E_P-E_A-E_{S,j}
 -\frac{2L^2}{u_0}\left(2e^{-aL}+e^{-(1-b)L}+e^{-L}
                      +\frac L{\log2}e^{-L/2}\right).}
\]
The quantity that increases is **\(L K_j(L)\)**. In (8), multiplication by \(L\) leaves an affine main term; the net slope \(O-G(1+\epsilon)e^{2\ell}M/(2t_3)\) exceeds .05215. The boundary term becomes a constant. Every remaining loss times \(L\) decreases: expand the positive exponential terms and use that \(L^m e^{-vL}\) decreases for \(vL>m\). In particular \((1/2-t_i/k)467>5\) for each level; powers up to six from the unrestricted-center estimate have exponent at least \(a\). All estimates frozen at 467 are in their monotone ranges. This proves positivity over the continuous intervals from their lower endpoints.

| \(L\) | Principal triple upper charge | Ordinary error | Switched error | Certified sign or margin |
|---:|---:|---:|---:|---:|
| 468.438102 | 2.948585683 | .046519386 | .016457293 | \(K_4<-5.97\cdot10^{-10}\) |
| 468.438103 | 2.948585683 | .046519385 | .016457292 | \(K_4>8.49\cdot10^{-10}\) |
| 469 | 2.948598653 | .046094100 | .016064211 | \(K_4>.00080539\) |
| 640 | 2.951487663 | .002544699 | .000031848 | \(K_6>.05749\) |
| 827.47 | 2.953282832 | .000090691 | .000000029 | \(K_6>.05818\) |

All displayed charges are rounded up. \(O>3.0115623596\), \(d_1<.000121077\), \(d_2<.03670131\) and the elementary charge at the root is \(<2.18\cdot10^{-13}\). The root enclosure is for the computed bound, including its fixed uniform allowances. Its sign change says nothing about existence of a counterexample below it. The basic and one-piece integer thresholds in the first table have a negative bound at the preceding integer. The parameter search was local.

The scripts use python-flint 0.9.0 with exact integers, rationals and outward-rounded Arb/Acb balls. The finite head and \(5{,}761{,}454\) odd primes below \(10^8\) are checked at 144 bits. The main calculation uses 176 bits. Complex quadrature uses analytic branch checks on the logarithms. An independent quadrature of the original delay functions agrees with (4) to \(10^{-44}\). At \(L=469\), direct integration of the continuous convolution, using monotone upper and lower sums, encloses its scaled mass between 1.51905002 and 1.51910045, below the analytic upper bound 1.51922000. The mesh in this cross-check is only for the triple integration.

For the shortest proof, run the head certificate and the scalar script with `--plain`. This skips the smooth-modulus table, the boundary-slope integrals and the individual-character estimate of Lee. `--one-piece` checks the 475 endpoint with the two sharper counts.

~~~sh
set -o pipefail
nice -n 10 ../../.venv/bin/python -B p8_weights.py | head -4
nice -n 10 ../../.venv/bin/python -B p8_density.py | tail -5
nice -n 10 ../../.venv/bin/python -B p8_certificate.py | tail -12
nice -n 10 ../../.venv/bin/python -B p8_crosscheck.py | head -4
~~~

The scripts ran locally. The sandbox denied the requested niceness change and inherited nice value 5. Context7 returned its monthly quota notice; the interval API was checked against the tagged source. The public source tree was read as text only. The certificate has no runtime dependency on it or on earlier project scripts. [Scalar certificate](p8_certificate.py) · [Independent integral check](p8_crosscheck.py) · [python-flint tagged Arb implementation](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

## Scope of the comparison

Positive-term Buchstab iteration and optimized combinatorial sieves have prior art, including Brady's treatment of the Jacobsthal problem. Halberstam used a Selberg upper bound in Chen's theorem. BS and BJS give explicit Chen theorems; Hubbard's 2026 improvement changes parameters in the published GRH argument under the listed sieve hypotheses. The public all-even result already covers this interval. The contribution documented here is the raw-cap, model-positive recursion with its four-prime initial bound, the single-step integral comparison (2), and its combination with the differenced prime weight and explicit triple boundary to obtain this shorter half-line certificate. [Brady, *Sieves and Iteration Rules*, §§7.1–7.2](https://www.notzeb.com/phd-thesis.pdf) · [Halberstam](https://www.numdam.org/article/AST_1975__24-25__281_0.pdf) · [BS, journal version](https://doi.org/10.1007/s11139-024-00866-x) · [BJS](https://arxiv.org/abs/2207.09452) · [Hubbard, v4](https://hexagonmath.org/2610.00560v4) · [Our Proof Project archive](https://zenodo.org/records/24603388)

Round 2 already used prime reciprocal convolution in a two-cell calculation. Here the density is evaluated at the moving product boundary, and its derivative gives a uniform signed correction. The 2026 roughness preprint uses Buchstab refinement for sufficiently large \(N\) with a lower bound on the least factor. The November restricted-sieve preprint isolates a high-modulus remainder. These comparisons do not establish priority for a general sieve construction. The complete independent all-even theorem remains open in this project. [Round 2](CODEX_ROUND2.md) · [Roughness-explicit preprint](https://zenodo.org/records/20377091) · [Restricted Chen sieve preprint](https://www.preprints.org/manuscript/202611.0694)
