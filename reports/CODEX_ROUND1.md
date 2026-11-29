> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

PARTIAL RESULT
Proved a smaller ordinary square-tail bound and a stronger GRH zero-sum bound. Rebuilt both terminal charges on all 2,020 cells. On 889 consecutive cells the entire finite square calculation can also be omitted.
The ordinary lower sieve, its half-upper subtraction, the switched principal term and the switched character remainder still enter from the public records. The all-even theorem remains independently unverified.

## Scope and prior work

The public claim under Dirichlet GRH, including RH, is that every even \(N\ge4\) is \(p+m\), with \(p\) prime and \(m\) prime or a product of two distinct primes. The target folder initially had no previous Codex round or referee file. At revision `d5de7d8279fa276736c7413eae9557bd59670378`, Section 4 has 2,019 cells for \(43\le\log N\le4600\). The archived bridge \([42.83,43]\) supplies cell 2,020. The published V4 internal review predates the current exposition. The current text charges deleted prime powers on the true sifted indicator before applying the upper sieve, requires monotone costs for its primitive count and log moment, and permits clipping the combined zero-count constant after multiplication. No local referee fixes were pending. [Pinned Section 4](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/tree/d5de7d8279fa276736c7413eae9557bd59670378/section-4) · [V4 review](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/review/V4_impl_REPORT.md)

## A smaller square charge

Write \(L=\log N\). The ordinary sieve has cutoff \(z\ge3\). If a surviving complement \(m=N-t=q^2k\) is divisible by a prime square with \(q>z\), then \((k,6)=1\). Indeed \((t,N)=1\) excludes every prime divisor of \(N\) from \(m\). Any other prime among 2 and 3 is removed by the sieve (and \(N\) is even). Set \(A=N/q^2\ge1\). The two weights on \(m\) are \(f_1(u)=u\) and \(f_2(u)=u(1-u)\), with \(u=m/N\). Then
\[
\sum_{\substack{k\le A\\(k,6)=1}} f_1(k/A)\le A/6+1,\qquad
\sum_{\substack{k\le A\\(k,6)=1}} f_2(k/A)\le A/18+1/4.
\]

For a proof let \(C(x)\) count positive integers up to \(x\) coprime to 6, \(D(x)=C(x)-x/3\), and \(F(x)=\int_0^x D(s)\,ds\). Both discrepancies are 6-periodic. On \([0,6]\),
\[
F(x)=-x^2/6+(x-1)_++(x-5)_+,\qquad D(x)\le2/3,\quad -1/6\le F(x)\le1/2 .
\]
Partial summation gives the first discrepancy from \(A/6\) as \(D(A)-F(A)/A\le5/6\). Two integrations by parts give the second discrepancy from \(A/18\) as \(F(A)/A-2A^{-2}\int_0^A F\le5/(6A)\). This is at most \(1/4\) for \(A\ge10/3\). Below that value only \(k=1\) contributes, with weight at most \(1/4\). The proof includes integral \(A\) and its endpoint sample.

Use \(c=2,6\) and \(M=1,1/4\) for the two weights respectively, so the normalization is \(X=N/c\) and \(M=\max f\). On a cell \([a,b]\), let \(v\le V_N(z)\) be positive. For any \(Q\ge z\), the cost of all primes \(q>Q\), including the sample errors, all proper prime powers in \(t\), and \(m=1\), in units \(XV_N(z)\), is at most
\[
 E(Q)=\frac{b}{3v}\sum_{q>Q,\ q\ {\rm prime}}q^{-2}
       +\frac{3cMa}{v}e^{-a/2}.
\]
Indeed \(\Lambda(t)\le L\), the main sums per \(q\) give \(N/(3cq^2)\), and there are at most \(\sqrt N\) sample errors of size \(ML\). Each proper prime-power chain contributes at most \(ML\), with at most \(\sqrt N\) roots. The unit complement costs at most \(ML\), and \(L e^{-L/2}\) is decreasing here. The public formula uses \(b/(2v)\) with the same secondary allowance. Taking \(Q=z\) also removes the finite square column altogether when the resulting margin stays positive. [Ordinary budget, lines 311–322](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/verifier/ordinary.py#L311-L322)

## Cell certificate and its inputs

The independent script reconstructs each rational cell from the cover parameters. It verifies \(z<y,\ zy^3>e^b\), the ordinary level limit, and the square cutoff. It constructs primes through \(B=10^6\) by Eratosthenes, rounds the finite product \(\prod_{3\le p\le z}(p-2)/(p-1)\) down at every step, and rounds each retained \(1/p^2\) up. For \(z>B\) it multiplies the product at \(B\) by \(\sqrt{(B-2)/(z-1)}\). This lower factor follows by including every odd \(n>B\) and pairing \(n\) with the preceding even integer, whose factor is smaller. The paired product telescopes. The remaining inverse-square sum above any \(x\) is at most \(1/\lfloor x\rfloor\), by integral comparison over integers.

For the switched endpoint write \(s=\theta_{\max}a/3\), an upper bound on the log of every switched cutoff. Each small prime \(t\) determines at most one sorted prime triple from \(N-t\). The linear endpoint charge per group is at most \(2b e^{s-a}/v\). The quadratic weight contributes another factor \(t/N\) and gives \(6b e^{2(s-a)}/v\). Separate-level runs are charged for at most the number of interior split parameters plus two groups. Both this charge and \(E(Q)\) at the public ordinary cutoff fit the two printed upper endpoints on every cell.

For each admissible printed candidate we subtract from its cell's printed `lower` the printed `half-upper` and `squares`, our \(E(Q)\), its printed switched `main` and `remainder`, and our switched endpoint. We take the largest resulting lower bound per cell. The table gives lower bounds for the minima, rounded down. The printed-budget column instead uses the public switch budget and all three printed switched costs. All margins in this table depend on the remaining published inputs.

| Range of \(\log N\) | Cells | Printed-budget minimum | Minimum with rebuilt charges | Cell attaining both minima |
|---|---:|---:|---:|---|
| \([42.83,43]\) | 1 | 0.005563910 | 0.005613563178585 | \([42.83,43]\) |
| \([43,106]\) | 1,295 | 0.000011896 | 0.000020253883414 | \([949/16,15185/256]\) |
| \([106,4600]\) | 724 | 0.000295718 | 0.000295717999999 | \([310,315]\) |

The last row uses separately rounded ordinary inputs, which explains why its displayed lower bound can be slightly smaller. With \(Q=z\) and the printed finite square column discarded, **894 cells** still have positive margins. They include all **889 cells in \([93,4600]\)**, where the smallest resulting margin exceeds \(0.000295040664857\) on \([310,315]\). On this suffix only four substantive printed inputs remain. The other cells failing this coarser test supply no counterexample.

## A sharper GRH input for the ordinary quadratic sieve

For a primitive Dirichlet character \(\chi\) of conductor \(D\), let \(\delta\) indicate the principal character. Under GRH its nontrivial zeros are \(\rho=1/2+i\gamma\), counted with multiplicity. The public equation (30) bounds \(B_\chi=\sum_\rho |(\rho+1)(\rho+2)|^{-1}\) by \((50/193)\log D-1/16+(3/5)\delta\). We obtain
\[
 B_\chi \le 0.254602\log D-0.09378+\tfrac7{12}\delta .
\]
Every coefficient change improves the bound for \(D\ge1\). The calculation above used the public switched remainder and does not credit this improvement to any cell. [Equation (30) and its use](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/blob/d5de7d8279fa276736c7413eae9557bd59670378/section-4/analytic-bounds.tex#L604-L650)

Put \(C=\gamma^2+17/4\). The target kernel is \(1/\sqrt{C^2-4}\). Apply arithmetic–geometric mean to \(1/C\) and \(C/(C^2-4)\), then use partial fractions. This gives the pointwise upper bound \(\sum_j w_j/(\gamma^2+\alpha_j^2)\) with
\[
 (\alpha_j)=(3/2,\sqrt{17}/2,5/2),\qquad (w_j)=(1/4,1/2,1/4).
\]
At \(\sigma=1/2+\alpha>1\), the real logarithmic derivative of the completed \(L\)-function gives
\[
 \sum_\rho\frac{\alpha}{\alpha^2+\gamma^2}
 =\tfrac12\log(D/\pi)+\tfrac12\psi((\sigma+\kappa)/2)
  +\Re(L'/L)(\sigma,\chi)+\delta(1/\sigma+1/(\sigma-1)),
\]
where \(\kappa\) is the parity. In the Hadamard product the real constant cancels by evaluating on the critical line away from zeros, using the functional equation. Subtracting the two real parts yields the displayed identity, with the two pole terms from the completed zeta function. The digamma factor is increasing, so \(\kappa=1\) gives an upper bound.

At an unramified prime put \(r=p^{-\sigma}\), \(\xi=\chi(p)r\). The real part of \(-\xi/(1-\xi)\) is largest at \(\xi=-r\), where it is \(r/(1+r)\). The ramified term is zero. Summing the absolutely convergent prime series yields
\[
 \Re(L'/L)(\sigma,\chi)
 \le -(\zeta'/\zeta)(\sigma)+2(\zeta'/\zeta)(2\sigma).
\]
Multiply by \(w_j/\alpha_j\) and sum. The pole coefficient is \(\sum_j2w_j/(\alpha_j^2-1/4)=7/12\). The slope \(\sum_jw_j/(2\alpha_j)\) and intercept have the following certified enclosures (each printed center has absolute error below \(10^{-60}\)).

~~~
slope       0.254601145851499820092786564391394422308250957609028051992116673718
intercept  -0.0937840071366647015769922798256301259482842818479299466686120174963
~~~

## Literature check and reproduction

As of 2026-11-28, Grenié–Molteni already use linear combinations of logarithmic-derivative kernels to majorize zero sums. The specific bound here is a comparison to equation (30). Searches for the paired decimals, the shifted quadratic kernel, and “Chen Goldbach odd multiples square cutoff coprime to 6” found no matching reported bound. Exact-title and audit searches covered arXiv, GitHub, Zenodo, Hexagon, and web-indexed Preprints.org, OpenReview, ResearchGate and Scholar results. No independent published validation of the all-even claim surfaced. No priority claim follows from these searches. [Grenié–Molteni, §4](https://arxiv.org/pdf/1312.4465#page=11) · [All-even project archive](https://zenodo.org/records/24603388)

The published Bordignon–Starichkova GRH threshold is \(\exp(\exp(14))\). The target statement quotes the older preprint value \(15.85\). A later preprint reports \(13.375\) under its stated inputs. For the unconditional problem BJS give \(32.7\), and a separate preprint claims \(29.28\). This round did not verify the later threshold claims. [GRH journal article](https://link.springer.com/article/10.1007/s11139-024-00866-x) · [GRH retuning preprint](https://hexagonmath.org/pdf/2610.00560v4) · [BJS](https://arxiv.org/abs/2207.09452) · [Unconditional preprint](https://doi.org/10.5281/zenodo.21453265)

Run `../../.venv/bin/python -B codex_kernel.py` and `../../.venv/bin/python -B codex_cells.py` in this folder. Both passed with python-flint 0.9.0. The first uses 288-bit Arb, and the second uses exact rational cells, fixed-point integer prime products/sums and 272-bit Arb. Only pinned plaintext data are fetched by the latter. Both terminal estimates are rounded up onto a \(10^{-55}\) grid. Context7 returned its monthly quota error, so Arb functionality was checked against the tagged source. [python-flint 0.9.0](https://github.com/flintlib/python-flint/tree/0.9.0/src/flint/types)

The next independent target is the switched character remainder on \([949/16,15185/256]\), including its full conductor weights and zero-count inputs. A proof for all even integers requires the remaining components throughout the range.
