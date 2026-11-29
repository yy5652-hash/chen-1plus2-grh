> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

PARTIAL
Assuming Dirichlet GRH, one explicit lower bound proves the squarefree Chen conclusion for every even N with log N ≥ 827.473721. It uses no middle-range cell data.
The interval 43 ≤ log N < 827.473721 remains open for this route. Its fixed-parameter lower bound already changes sign between 827.473720 and 827.473721.

## Result and scale of the losses

Let \(L=\log N\), let \(C(N)\) count primes \(p<N\) for which \(N-p\) is prime or a product of two distinct primes, and put
\[
 C_* = 2e^{-\gamma}\prod_{p>2}(1-(p-1)^{-2}),\qquad
 U_N=C_*\prod_{p\mid N,\ p>2}(p-1)/(p-2),\qquad
 \Theta=U_N\,\operatorname{li}(N)/L.
\]
The inequality derived below is \(C(N)/\Theta\ge K(L)\). The following numbers are directed bounds. A row at the integer 828 gives a wider margin for reproduction.

| \(L\) | Ordinary term, lower | Switched main, upper | Ordinary progression error, upper | Switched error, upper | Elementary costs, upper | \(K(L)\), lower |
|---:|---:|---:|---:|---:|---:|---:|
| 828 | 3.0999780865 | 3.0662479630 | 0.0255723969 | 0.0077652032 | \(2.34\,10^{-27}\) | 0.00039252 |
| 4600 | 3.0999780865 | 3.0590602369 | \(2.37\,10^{-39}\) | \(1.43\,10^{-49}\) | \(9.78\,10^{-176}\) | 0.04091784 |

The principal triple count consumes about 99% of the ordinary surplus at 828. The remaining budget is about 0.03373. Ordinary progression errors consume about 76% of that budget, switched errors another 23%. The certified integration error in the ordinary term is below one billionth. The sign change localizes the limit of **this scalar inequality with these fixed constants**. We have no optimality result over sieve parameters and no counterexample to a representation.

The published all-even manuscript uses its Section 3 inequality for \(L\ge4600\) and a separate weighted certificate below 4600. We reuse and derive its averaged Rosser-weight comparison. Our modulus allowance, smooth-modulus count, symmetric large-prime switch, and scalar inequality are given below. Independence here is from the finite certificate and its analytic budgets. The common sieve lemma is identified in the derivation. The new switch puts a prime of size at least \(N^b\) in the character column, and bounds how many semiprimes enter each short interval in the other column. [Pinned Global_1_2.pdf, pp. 17–24, (3.1) and (3.6)–(3.11)](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf)

## Why retuning the original published parameters cannot reach 4600

The GRH paper has two authors, Bordignon and Starichkova (BS). Its arXiv version gives \(L>e^{15.85}\), the journal gives \(L>e^{14}\). In the preprint the ordinary upper sieve needs \(\alpha_2<1/24\), \(\alpha_2 L\ge u+(A+1)\log L\), and its prime-product Lemma 8 starts at \(u=9551\). Its upper-sieve theorem separately assumes \(L\ge e^{15}\). The journal parameter ranges transcribed in Hubbard's Table 3 start at \(u=400\). Even after dropping the positive log term, \(4600/24<192<400\). The original head-prime product allowance already consumes too much distribution level. Hubbard reports \(e^{13.375}\) for \(L\) under the additional sieve hypotheses in his Theorem 1. [BS preprint, p. 6, p. 14 (21)–(22), and §5.4](https://arxiv.org/pdf/2211.08844) · [BS journal article](https://doi.org/10.1007/s11139-024-00866-x) · [Hubbard, pp. 2 and 7](https://hexagonmath.org/pdf/2610.00560v4)

There is a stronger quantitative obstruction for the common-level choice used in these retunings. Give that choice *every* finite-error allowance back, set \(a=1/8,\ b=1/3,\ t=1/2-\alpha\), and put \(c=\int_a^b\log(2-3u)\,du/[u(1-u)]\). The three ideal linear-sieve main terms then leave
\[
 {e^\gamma\over t}\left[\log\!\frac{(t-a)(t-b)}{ab}-c\right].
\]
This follows from \(sf(s)=2e^\gamma\log(s-1)\) for \(2\le s\le4\) and \(sF(s)=2e^\gamma\) for \(1\le s\le3\). Positive surplus requires \(\alpha<0.004831070\). Even with no log-power reserve, \(L>1,976,994\) for \(u=9551\), or \(L>82,797\) for \(u=400\), using the unrounded root. These are necessary conditions for this particular architecture. The root follows by solving \((t-a)(t-b)=ab e^c\), with a two-sided Arb enclosure of \(c\). [BS §5.4](https://arxiv.org/pdf/2211.08844#page=22)

## Parameters, combinatorics and prime inputs

The following decimals are exact. Sieve primes are strictly below the cutoff.
\[
\begin{gathered}
 a=.091486,\quad b=.302838,\quad a+3b=1,\quad z=N^a,\quad y=N^b,\quad c_0=1-2b,\\
 t_1=.473687,\quad t_2=.475743,\quad t_3=.470274,\quad \ell=.001265,\\
 k=.99939,\quad d_0=.507,\quad U_0=.74130,\quad v=10^{-9},\quad L_b=827,\\
 H_i=\exp((t_i L+d_0)/k),\qquad h_i=H_i/\sqrt N.
\end{gathered}
\]
All auxiliary bounds below hold for \(L\ge L_b\). Write \(A=\{N-p:p<N,\ (p,N)=1\}\). On each survivor of the sieve at \(z\), use weight \(1-\tfrac12\#\{q\mid N-p:z\le q<y,\ q\ \mathrm{prime}\}\). A nonsquarefree survivor costs at most one, and their total costs at most \(2N/z\) by summing \(N/j^2\) over integers \(j\ge z\). Pay another \(y+1\) for \(p<y\) and \(N-p=1\). Any remaining unwanted survivor with positive weight has exactly three distinct factors. Indeed at most one factor is below \(y\), and four factors would make the product at least \(zy^3=N\).

Use ordered triples \(q,r,s\), with \(r,s\ge y\). Give \(q\) weight \(\rho=1\) on \([z,y)\), and \(2/3\) on \([y,N^{c_0}]\). Subtract a quarter of this weighted triple sieve at cutoff \(y\). A triple with one medium prime has two orders and loses \(1/2\). Three large primes give six orders and lose one. The square deduction already covers diagonals. Allow repeated primes and omit coprimality with \(N\) in the upper count. Positivity allows both enlargements. This proves the analogue of (3.1), with elementary cost \((2N/z+y+1)/\Theta\). [Global_1_2.pdf, pp. 18 and 25, (3.1) and the zero-medium/one-medium split](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf)

For \(x\ge z\) put \(E(x)=3\log x/(8\pi\sqrt x)\). Under RH the absolute error in the prime reciprocal sum relative to \(\log\log x+B_1\) is at most \(E(x)<v\). The relative errors in the usual Mertens product and its inverse are each at most \(E(x)\). Left limits give the same estimates with strict cutoffs. With \(V_N(x)=\prod_{p<x,\ p\nmid N}(1-1/(p-1))\), at \(x=z,y\) we have
\[
 1-v< V_N(x)\log x/U_N <1+v .
\]
Indeed the unrestricted odd-prime product equals \(2\prod_{p<x}(1-1/p)\prod_{2<p<x}(1-(p-1)^{-2})\). The missing infinite tail of the latter is at least \(1-1/(x-2)\). Divisors of \(N\) at or above \(x\) give a lower correction at least \(1-L/((x-1)\log2)\). The script checks both comparisons at the smallest cutoff. [Lee–Nosal, Corollary 1.3, (5)–(7)](https://arxiv.org/html/2312.05628v4#S1)

Use Schoenfeld's RH bound \(|\pi(x)-\operatorname{li}(x)|\le\sqrt x\log x/(8\pi)\) above 2657. For \(T=\log x\ge20\), the ratio \(T\operatorname{li}(x)/x\) lies between \(1+1/T\) and \(1+1/T+3/T^2\), by differentiation and verification at \(T=20\). Consequently \(P=L\operatorname{li}(N)/N\ge1+1/L\) and \(\pi(x)\le(1+3.36/L)x/\log x\) for \(x\ge y\). For odd \(d\le H_i\), \((d,N)=1\), the ordinary progression error centered directly at \(\operatorname{li}(N)/\varphi(d)\) is at most \(0.182\sqrt N L\). Use BS Lemma 3 with \(X_2=N\), deleting its negative term in \(q_G\), and allow \(L/\log 2+1\) deleted primes. Modulus one follows from Schoenfeld. On the switched endpoints with \(\log x\ge bL\), the same positive coefficient is \(<0.64\) for \(3\le d\le\sqrt x\). All the positive terms of this coefficient decrease there. [BS, pp. 2–3, Lemmas 1, 3 and 5](https://arxiv.org/pdf/2211.08844#page=3)

## Sieve mass and a modulus bound without a head primorial

Write \(W(p)=\prod_{3\le q<p}(1-1/(q-1))\) over primes. For each odd prime \(p<x\), let \(g_p=1/(p-1)\) and \(J_p=(\log x)W(x)/W(p)\). Its label \(\tau_p\) has density \(J_p/(g_p\tau^2)\) on \([J_p,J_p/(1-g_p)]\). The intervals are ordered, consecutive and disjoint in their interiors. The labels are independent, including when some primes are subsequently dropped because they divide \(N\).

In the expansion of the sieve by decreasing primes, keep the prefix \(p_1>\cdots>p_j\) only if its tested prefixes satisfy \(\sum_{i\le j}\tau_{p_i}+2\tau_{p_j}<\log D\). Test odd positions for an upper weight and even positions for a lower weight. Each omitted subtree has the sign of its root after its smaller factors are expanded, both for divisibility indicators and for local densities. The pointwise sieve inequalities survive averaging. The averaged coefficients have absolute value at most one.

For completeness, after dividing the main-term error by the sieve product, a first rejected prefix of length \(n\) costs at most \(\prod_i g_{p_i}(\log x)/J_{p_n}\). Completing missing primes in this product bound increases it. Averaging, the first \(n-1\) coordinates contribute at most \(d\tau/\tau\) and the last contributes \((\log x)d\tau/\tau^2\). After scaling by \(\log x\), enlarge the disjoint boxes to the ordered unit simplex with the same first rejection. Write \(T_n(s)\) for this integral, \(s=\log D/\log x\). Then \(T_1=(3/s-1)_+\). Scaling all later coordinates by the first gives \(sT_n(s)=\int_{s}^{\infty}T_{n-1}(w-1)\,dw\) for even \(n\), lower limit \(\max(s,3)\) for odd \(n\ge3\). The classical delay equations for \(F,f\), together with \(F\ge1\ge f\), give
\[
 F(s)-1\ge T_1(s)+s^{-1}\int_{\max(s,3)}^\infty (1-f(w-1))\,dw,\qquad
 1-f(s)\ge s^{-1}\int_s^\infty(F(w-1)-1)\,dw.
\]
Integrate the delay equations to a finite upper endpoint with nonnegative boundary term, then increase the endpoint. Iteration bounds the odd partial sums by \(F-1\) for \(s\ge1\), the even sums by \(1-f\) for \(s\ge2\). This proves the required upper and lower mass comparisons at \(V_N(x)F(s)\) and \(V_N(x)f(s)\). [Global_1_2.pdf, pp. 19–20, prime labels and parity recursion](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf)

Our support estimate is
\[
 J_p\ge k\log p-e_p,\qquad e_p\ge0,\qquad \sum_p e_p<d_0 .
\]
For \(p\ge B=10^7\), the Mertens inverse-product estimate and the twin-product tail give \(J_p/\log p\ge(1-v)(1-E(B))(1-1/(B-2))>0.99939149\). For \(p<B\), use \(J_p\ge U_0/W(p)\). An Eratosthenes sieve and Arb products certify \(C_*(1-v)>0.74130815\), using the same tail bound above \(B\). Only \(3,5,11\) have a positive deficit \(k\log p-U_0/W(p)\), with total \(<0.506771\). Every retained modulus has label sum at most \(\log D\), including an untested last prime paid for by the previous test, or a singleton paid for by \(\log x\le\log D\). Use \(D=N^{t_1},N^{t_2}/q,N^{t_3}\) respectively. Thus the real moduli are at most \(H_i\). In the middle branch multiplying by \(q\) costs no extra slack since \(k<1\). All \(H_i<\sqrt N\).

## The ordinary surplus and its progression cost

Here are explicit constants for the scalar inequality. Put \(G=e^\gamma,\ s_i=t_i/a\). For \(H=s-4\), define
\[
 I_j(s)=\int_0^H {\log(1+x)\over2+x}
  \left[\log{3+H\over3+x}+j\log(1+H-x)\right]dx .
\]
The ordinary main term in units \(\Theta\) is at least \(O=(1-v)(M_0-M_1)\), where
\[
 M_0={2G\over t_1}[\log(s_1-1)+I_0(s_1)],\qquad
 M_1={1\over1-v}\left\{{G\over t_2}\left[\log{(s_2-1)b\over t_2-b}+I_1(s_2)\right]+{2vG\over t_2-b}\right\}.
\]
The subtraction uses \(1/(q-1)\le(1-v)^{-1}/q\). Partial summation with the nondecreasing \(F((t_2-u)/a)\), \(u=\log q/L\), costs at most \(2vF((t_2-b)/a)\) before dividing by \(2a\). Here \(4<s_i<6\) and \(1<(t_2-b)/a<3\). The delay equations give \(sf(s)/(2G)=\log(s-1)+I_0(s)\). For the upper integral change variables \(r=(t_2-u)/a\) and use \(s/[r(s-r)]=1/r+1/(s-r)\). The correction where \(r>3\) gives \(I_1(s_2)\). This recovers the two formulas with separate levels. The positive difference allows the common product factor to be bounded below just once. [Global_1_2.pdf, pp. 21–24, (3.6), (3.8) and the two integral identities](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf)

For \(X\ge z^s\) let \(D(s)X\) bound the number of odd squarefree integers \(\le X\) whose prime factors are all below \(z\). Put \(T=aL_b\). Use the minimum of \(0.43\) and
\[
 e^{-7}+ {0.43(1+2/T)^j\over\prod_{i=0}^{j-1}(s-7/T-i)}
 \qquad (1\le j\le5,\ (s-j)T>8.1).
\]
All \(X\) in use exceed 3000. The residue restrictions \(2\nmid m,\ 9\nmid m,\ 25\nmid m\) admit at most \((96/225)X+4<0.43X\) integers. Remove \(m\le Xe^{-7}\). In each remaining squarefree integer, the sum over ordered distinct prime divisors of the product of \(j\) logarithms is at least \(\prod_{i<j}(\log X-7-i\log z)\), by successively removing at most \(\log z\). For an ordered tuple with product \(P_j\), its possible cofactors number at most \(0.43X/P_j\) since \(X/P_j\ge e^{8.1}>3000\). Finally \(\sum_{p<z}(\log p)/p\le\log z+2\), using \(\sum_{p<z}\lfloor z/p\rfloor\log p\le \log(\lfloor z\rfloor!)\le z\log z\) and \(\vartheta(z)\le2z\) from Schoenfeld. These observations give the displayed bound uniformly at \(L\ge L_b\).

Set \(D_1=D(t_1/(ka))\). Divide \([a,b]\) into 256 equal parts \([u,w]\) and set \(D_2=\sum_{[u,w]}(\log(w/u)+2v)D((t_2/k-w)/a)\). These divisions bound one fixed prime-exponent integral independently of \(N\). Indeed \(H_2/q\ge z^{(t_2/k-w)/a}\), and \(\sum 1/q\le\log(w/u)+2v\) in that band. Each \(qd\) has exactly one prime factor at or above \(z\). Hence the normalized ordinary error is at most
\[
 E_A(L)={0.182L^3\over U_0}\left(D_1h_1+\tfrac12D_2h_2\right).
\]
Arb gives \(D_1<0.004268,\ D_2<0.090197\).

## Switching onto a large prime

Put \(n=qr\), with \(q\) weighted as above, \(r\ge y\). Partition \(zy\le n<N/y\) into geometric intervals \([V,X)\), \(X=e^\ell V\). Enlarge each block by allowing all independent primes \(y\le s\le Y=N/V\). Use the full last block. This costs at most \(B_L=1+(1-a-2b)L/\ell\) blocks, each with \(W=XY=e^\ell N\). Enlarged complements of either sign can be sifted by divisibility. The weight on \(n\) is at most \(4/3\). If \(n\) has a prime below \(y\), that prime is unique here. Otherwise at most two orders give weight \(2/3\) each.

**Principal mass.** Write \(c\) for the integral of \(\log((1-b-u)/b)/[u(1-u)]\) over \([a,b]\), plus \(2/3\) times its integral over \([b,c_0]\). For the coefficient in the certificate replace both integrals by the following explicit *upper* sum on their respective intervals \([l,h]\):
\[
 c_{60}(l,h)=A\log(h/l)+\sum_{m=1}^{60}
 \left(A-\sum_{j=1}^m{(1-b)^{-j}\over j}\right){h^m-l^m\over m},
 \qquad A=\log((1-b)/b).
\]
Every omitted coefficient is negative. Denote the resulting total by \(c^+\). Then the switched main term, including the quarter weight, is at most
\[
 M(L)={G(1+v)e^\ell\over t_3}(1+2.36/L)
 \left[c^+ +3v+(\log(c_0/a)+2v)(4v+6\ell/L)\right].
\]
To verify this, count \(s\le e^\ell N/(qr)\) using the prime-count bound at \(x\ge y\). Replace its log denominator by \(L-\log q-\log r>0\). For fixed \(q=N^u\), the reciprocal-prime integral over \(r\) from \(y\) to \(N/(qy)\) is
\[
 L^{-1}\int_b^{1-u-b}{dw\over w(1-u-w)}
   ={2\over L(1-u)}\log{1-u-b\over b}.
\]
The enlargement of its upper endpoint by \(\ell/L\) in \(w\) costs at most \(12\ell/L^2\), since \(1/[b(b-\ell/L)]<12\). The reciprocal-prime error is at most \(8v/L\) since the increasing weight is \(\le4/L\). In the outer reciprocal-prime sum, the displayed integral times \(L\rho\) is nonnegative, decreasing and bounded by 3. Differentiation uses \(\log x<1+1/x\) for \(1\le x\le(1-b)/b\). Its discrepancy therefore costs at most \(6v/L\), including the downward step at \(y\). All endpoint conventions follow from the left and right Mertens bounds. Multiply by \(V_N(y)F(t_3/b)/4\). Here \(F(t_3/b)=2Gb/t_3\), and dividing by \(P\) reduces \(1+3.36/L\) to at most \(1+2.36/L\).

**Error in a block.** Divide the coefficients of \(n\) by \(4/3\) temporarily. They are in \([0,1]\) and have support of size at most \(6\ell X/L\). For each eligible \(q\), \(x=X/q\ge y\), and \(r\) lies between \(xe^{-\ell}\) and \(x\). The two Schoenfeld errors and endpoint corrections bound the count by
\[
 {\ell x\over L}\left[{1\over b-\ell/L}
     +{L^2e^{-bL/2}\over4\pi\ell}+{2Le^{-bL}\over\ell}\right]<4\ell x/L .
\]
The reciprocal sum over these primes is at most \(\log(c_0/a)+2v\), giving the claimed support bound. The other column has at most \(4Y/L\) primes.

For squarefree \(d\le H=H_3\), \((d,N)=1\), center first at the coprime count divided by \(\varphi(d)\). Character orthogonality leaves nonprincipal characters induced by primitive characters of conductor \(r_0>1\). Write \(d=r_0m\) with \((r_0,m)=1\). At fixed \(m\), restrict both columns to integers coprime to \(m\). Use \(\sum_{m\le H}\mu^2(m)/\varphi(m)\le1.1\log H\) and \(H\ge10^9\). [BS, Lemma 5 and §4](https://arxiv.org/pdf/2211.08844#page=3)

For \(r_0\le R_0=Y^{1/6}\), \(r_0^2\le y\) since \(Y\le N^{1-a-b}\) and \(1-a-b<3b\). The sum of a nonprincipal character on \([y,Y]\) over primes has size at most \(2\varphi(r_0)\sqrt Y L+\log H/\log2\), including the restriction at \(m\). This follows by summing the BS residue-class bound at **both** endpoints, with cancellation of each main term and two endpoint allowances. There are at most \(\varphi(r_0)\) characters, canceled by the conductor denominator. With the bound on the first column, their total per block is at most
\[
 (6\ell X/L)(1.1L)\big[2\sqrt Y L R_0^2+(L/\log2)R_0\big]
 \le 24\ell L W e^{-bL/6}.
\]

For dyadic ranges \([R,2R)\) above \(R_0\), Cauchy–Schwarz and the sharp multiplicative large sieve give the bound
\[
 {\sqrt{24\ell}\over L}
 \left[4R\sqrt W+2(\sqrt X+\sqrt Y)\sqrt W+W/R\right].
\]
Indeed the two squared-norm factors are bounded by \(6\ell X/L,\ 4Y/L\) and the sieve factors by \(X+4R^2,\ Y+4R^2\). At fixed \(m\), sum \(R\) only up to \(H/m\), giving \(\sum R<2H/m\). There are at most \(2L\) blocks and \(\sum1/R\le2/R_0\). Also \(X,Y\ge y\), and \(\sum_{m\ {\rm odd}}\mu^2(m)/(m\varphi(m))\le\exp(\sum_{j\ge3}1/(j(j-1)))=e^{1/2}\). Restoring the unrestricted center costs at most \(2W\omega(d)/(z\varphi(d))\) per modulus, since any removed factor is at least \(z\). Summing costs at most \(4WL^2e^{-aL}\). [Montgomery–Vaughan, *The Large Sieve*, multiplicative inequality](https://personal.science.psu.edu/rcv4/571s25/montgomery-vaughanII.pdf)

It follows, on restoring the \(4/3\), quarter weight, normalization and block count, that the full switched error is at most
\[
 E_S(L)={B_LL^2e^\ell\over3U_0}\left[
 24\ell L e^{-bL/6}
 +{\sqrt{24\ell}\over L}
  (14h_3+16L^2 e^{-bL/2}+2.2Le^{-bL/6})
 +4L^2e^{-aL}\right].
\]
In particular the conductor split saves \(e^{-bL/6}\), with \(b=.302838\). The small-prime-column switch in the public upper-range argument has \(e^{-.089L/6}\). [Global_1_2.pdf, pp. 22–23, (3.9)–(3.10)](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/Global_1_2.pdf)

## One scalar check for the half-line

Combining the preceding bounds gives
\[
 \boxed{\quad K(L)=O-M(L)-E_A(L)-E_S(L)
 -{L^2\over U_0}\big(2e^{-aL}+e^{-(1-b)L}+e^{-L}\big)\quad}.
\]
On \(L\ge827\), \(O\) is constant, \(M\) decreases, and all terms of the error budgets decrease. To check the latter, expand \(B_L\), and use that \(L^m e^{-cL}\) decreases once \(cL>m\). The largest power required is five. At 827 each of \(bL/6,\ aL,\ (1/2-t_i/k)L\) exceeds five. The side inequalities in the code are likewise worst at the lower endpoint, by differentiation of the displayed exponential and reciprocal bounds. This establishes positivity on a continuous half-line from one positive endpoint.

For \(I_0,I_1\) the script uses composite Simpson with 2048 panels, with absolute error at most \(6200 H^5/(180\cdot2048^4)\). On a complex disc of radius \(1/2\) about any \(x\in[0,H]\), \(0<H<2\), the continued integrand is bounded by 16. The first log divided by \(2+x\) is bounded by 2 and the other log terms together by 8, using the principal logs on the right half-plane. Cauchy's estimate gives fourth derivative \(<6200\). For the BS comparison only, the geometric tail of the 60-term series for \(b=1/3\) has magnitude \(<3/2^{60}\). All numerical sign decisions, including the last two at the zero bracket, require disjoint Arb intervals.

### Reproduction

Run in this folder with python-flint 0.9.0. The scripts take no inputs from the public tree. The first checks the finite prime products at 144 bits, the second checks the analytic constants, the integral remainders and the monotone scalar bound at 176 bits. The third separately integrates the original sieve functions using their dilogarithm primitive. Both of its values are inside the Simpson enclosures, and direct integration places the excess of the switched series upper bound between 1.09 and 1.10 times 10⁻¹⁸. The short-prime exponent partition is fixed once. The numerical optimizer used to choose the six decimal parameters is unnecessary to reproduce the certificate.

~~~sh
set -o pipefail
nice -n 10 ../../.venv/bin/python -B p6_support.py | head -8
nice -n 10 ../../.venv/bin/python -B p6_chen.py | tail -12
nice -n 10 ../../.venv/bin/python -B p6_integrals.py | head -5
~~~

All three completed locally. macOS declined the requested niceness change. Context7 reported its monthly quota, so the interval API was checked against the tagged python-flint source. The pinned source was read only as text. The certificate and proof have not undergone an external referee review. [python-flint 0.9.0 Arb implementation](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)
