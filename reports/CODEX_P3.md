> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

VERIFIED under RH for the switched principal term on all 2,020 closed cells, including complementary smoothing.
All 10,680 candidate rows pass. The least headroom below a printed principal bound is 0.00025120671472 on [4923/64, 1231/16] at θ = 0.390.
The minimum net margin is 0.00121916323599 on [261/4, 4177/64]. It uses the recorded ordinary budget, switched character remainder and small-prime endpoint. The all-even theorem remains outside this certificate.

## Results

The units are \(X V_N(z)\). For each exact rational cell, I computed an upper bound for the principal cost at each recorded candidate, subtracted it and the recorded remainder and endpoint from the recorded switch budget, then took the largest lower bound on that cell. All 2,020 cells have a positive result. The principal comparison itself uses neither the ordinary budget nor the other two switched costs. This audit uses the public revision `d5de7d8279fa276736c7413eae9557bd59670378`. [Global, pp. 25–26](public_src/Global_1_2.pdf#page=25) · [Analytic bounds, pp. 19–20, §§1.15–1.16](public_src/section-4/analytic-bounds.pdf#page=19)

| Range of \(\log N\) | Cells | Smallest rebuilt net lower bound | Exact minimizing cell | Selected level | Rebuilt principal upper bound there |
|---|---:|---:|---|---|---:|
| [42.83, 43] | 1 | 0.01205894194446 | [4283/100, 43] | mixed | 0.16654881205554 |
| [43, 106] | 1,295 | 0.00121916323599 | [261/4, 4177/64] | 0.386 | 0.16633236576401 |
| [106, 4600] | 724 | 0.00614009110680 | [265/2, 1061/8] | 0.414 | 0.18966219289320 |

At the net minimizer the subtraction is exactly \(0.176574955-0.16633236576401-0.009023425-0.000000001\). The tightest comparison with the public principal column occurs on a different row, where \(0.178514716-0.17826350928528=0.00025120671472\). There are zero failed principal comparisons and zero nonpositive cell maxima. The 400 cells using complementary ramps, the 303 mixed-level rows and the 383 cells admitting a zero-medium family are included. [Net minimizer, run 022](public_src/section-4/runs/022.log) · [Principal comparison, run 032](public_src/section-4/runs/032.log) · [Linear minimizer, run 080](public_src/section-4/runs/080.log) · [Archived bridge](public_src/review/replay/000.log)

## From the switched weight to a two-prime integral

Write \(L=\log N\in[a,b]\), \(Y=\log y\), \(m=qrs\), \(x=m/N\). The false-positive coefficient for a distinct triple is \(1/2\) with one medium prime and 1 with none. The quadratic normalization is \(X=N/6\). Multiplication of the weight by \(x\) converts the sum to reciprocal prime masses, since \(W(x)/N=xW(x)/(qrs)\). At \(w=\log(N/m)\ge0\) the resulting kernel is
\[
 F(w)=e^{-2w}(1-e^{-w})
 \left(1-\frac{1}{b}\sum_{j=1}^J\frac{e^{-jw}}j\right).
\]
It is zero off its support. The Taylor expansion of \(-\log(1-x)\) proves the weight majorization. The harmonic number \(H_J<b\) gives positivity. As a function of \(x\in(0,1)\), each positive factor in \(x^2(1-x)(1-\sum x^j/(bj))\) is log-concave. Thus each superlevel set of \(F(w)\) is an interval and \(F\le4/27\). Each reciprocal sum is multiplied by at most \(6b\). [Analytic bounds, p. 3, (3), and pp. 10–11, §1.9.2](public_src/section-4/analytic-bounds.pdf#page=10)

For the triangular weight \(X=N/2\), use \(s_0=1\), \(s_i=1-2^{-i}\), \(\delta=1/1000\), \(c=\lfloor10^{28}\log2\rfloor/(10^{28}b)\) and mixture weights \(1-Jc,c,\ldots,c\). At \(x\in[s_j,s_{j+1})\) at most \(j\) scaled components can lose their full height, and \(\log(1-x)\le-j\log2\). Each scaled term is bounded by the sharp cutoff \(m\le s_i e^\delta N\) with kernel \(F(w)=e^{-2w}\) on \(w\ge0\), where \(w=\log(s_i e^\delta N/m)\). The reciprocal mass multiplier is \(2b\,s_i^2 e^{2\delta}\) times its mixture weight. Endpoint strips can use the undiscounted envelope \(2b e^{2\delta}\). [Analytic bounds, pp. 4–5, (5)–(7)](public_src/section-4/analytic-bounds.pdf#page=4)

For the sharp one-medium core, keep \(q\) in its specified interval and sum both orders of \(r,s\ge y\) with coefficient \(1/4\). For the zero-medium core, take \(q\) as a smallest factor and sum \(r,s\ge q\) with coefficient \(1/2\). To see why repetitions are covered, the sharp zero-medium ordered family mass is bounded by \(1/6\) of the unrestricted ordered triple sum. Splitting by which coordinate attains the minimum and allowing ties bounds this by \(1/2\) of the sum with a prescribed minimum coordinate. The one-medium ordered pair sum already includes its diagonal. [Analytic bounds, p. 5, §1.4 and p. 19, §1.15](public_src/section-4/analytic-bounds.pdf#page=5)

Let \(d\mu(u)=\sum_p p^{-1}\delta_{\log p}(du)\), and suppose any subinterval of \([t,v-t]\) has \(\mu\)-mass at most its \(du/u\)-mass plus \(E\). Fix a first-prime bin with lower log \(l\), take \(t=Y\) or \(t=l\) for a sorted zero-medium triple, and put \(v=b-l\) plus the applicable scale shift. For a fixed value of one large variable, the layer-cake integral of the other kernel costs at most \(E\sup F\) beyond its continuous integral. Apply this twice, changing the order in the mixed integral. The outer discrete and continuous masses are bounded by \(\log((v-t)/t)+E\) and \(\log((v-t)/t)\). With \(D=v-2t>0\), the resulting upper bound is
\[
 \int_0^D F(w)K(v-w,t)\,dw+
 E\sup_{[0,D]}F\left(2\log\frac{v-t}{t}+E\right),\qquad
 K(s,t)=\frac2s\log\frac{s-t}{t}.
\]
For \(D<0\) the support is empty. At equality the rational log thresholds used here exclude a prime at the lower cutoff. The convolution follows by integrating \(1/[u(s-u)]\) from \(t\) to \(s-t\). On \(2t\le s\le v<7t/2\), \(s/(s-t)>\log((s-t)/t)\), so \(K'>0\). Differentiating again gives \(K''<0\). Consequently replacing the actual product log by its bin maximum increases the continuous contribution, and its tangent \(K(v,t)-w K'(v,t)\) gives an upper integrand. The two integrated moments of each \(e^{-kw}\) are \((1-e^{-kD})/k\) and \((1-e^{-kD})/k^2-De^{-kD}/k\). Arb evaluates the signed sums before directed rounding. This extends the bridge convolution to both weights and every chosen group. [Global, pp. 10–11, (2.7)–(2.8) and the displayed kernel \(H\)](public_src/Global_1_2.pdf#page=10) · [Analytic bounds, pp. 5, 10–11, (7) and §1.9.2](public_src/section-4/analytic-bounds.pdf#page=5)

For any subinterval of \([u,v]\), \(u\ge8\), an admissible discrepancy is
\[
 E= e^{-u/2}\min\left\{\frac{6u}{25},
 \frac{2u+\min((v-u)(u+1),\,2(u+3))}{25}\right\}.
\]
The first entry uses the two Mertens endpoints. The second follows by partial summation of \(\vartheta\), including its two endpoint errors and the integral of \((w+1)e^{-w/2}/25\). The integral through infinity contributes \(2(u+3)e^{-u/2}/25\). The hypotheses follow from RH. For logs in \([14,19]\), an independent odd-prime sieve and the crossed endpoints on a \(1/4096\) log mesh bound the entire range of \(\sum 1/p-\log u\) by 0.000117508655. The finite calculation rounds every reciprocal down onto a \(2^{-64}\) grid and adds one grid unit per prime for the upper endpoint. Intervals straddling 19 add the two discrepancy bounds. For the first prime, use the actual finite harmonic masses through log 19. Above 19 take suffix maxima of the outward-rounded bin costs, then use partial summation. A decreasing step function costs at most one prefix-discrepancy fee times its initial height. This also holds after the decreasing small-prime correction is applied and cut off. [Analytic bounds, pp. 1–2, §1.1](public_src/section-4/analytic-bounds.pdf#page=1) · [Lee–Nosal, Theorem 1.2(3) and Corollary 1.3(5)](https://arxiv.org/html/2312.05628v4)

## Complementary smoothing and residual strips

For first-group lower log \(l\), write \(T=(\log B-l)/2\), \(U=\log B-l-Y\), with \(\log B=b\) or \(b+\delta\). Two large factors above \(T\) would violate the original product support. In the zero-medium family the third factor has log at least \(Y=l\). With \(h_i\) the linear short heights, every term of \(\prod_i(h_i+(1-h_i))\) containing two deficits vanishes on that core. The remaining all-short term and the single designated-long terms therefore sum to one. Summing over orders gives coefficients \(1/4,1/2\) in one-medium groups and \(1/6,1/2\) in zero-medium groups. This accounts for the entire transition at \(T\), including the tapered first factor of the zero-medium group. The code checks \(0<\eta\le(T-Y)/2\) whenever complementary ramps are active. [Analytic bounds, p. 19, §1.15](public_src/section-4/analytic-bounds.pdf#page=19)

For each nonnegative family, first remove extras of the middle window, keeping the full last-variable support when charging them. Then bound the extras of the last window with the middle variable sharp at \(Y\). Its upper ramp past \(U\) contributes zero there by the product bound. Complementary groups only pay the lower strip of the all-short last variable and, if permitted, the lower middle strip of each family. In ordinary plateau groups the upper short and lower long strips at \(T\) are charged, together with the permitted upper middle strips. Every eligible family is charged for optional middle smoothing, independently of any spectral optimization or reported smoothing counts. [Analytic bounds, pp. 5, 7–8, §§1.4, 1.6, and pp. 17, 19, §§1.12.2, 1.15](public_src/section-4/analytic-bounds.pdf#page=7)

A linear strip of width \(d\) is an average of nested interval indicators. Its weighted reciprocal mass is bounded above by the mean of the 12 harmonic masses at widths \(id/12\), \(1\le i\le12\). For a strip with log endpoints \(p_0,p_1\), first log in \([l,r]\), and free prime in \([t,t']\), the attainable argument of the undiscounted kernel lies between \(d_0=\max(0,a+\delta'-r-p_1-t')\) and \(d_1=b+\delta'-l-p_0-t\), where \(\delta'=0\) or \(1/1000\). One more layer-cake comparison bounds the free prime by \(t^{-1}\int_{d_0}^{d_1}F+E\sup F\). For the quadratic envelope the integrand here is \(e^{-2w}-e^{-3w}\). For the triangular envelope it is \(e^{-2w}\). Multiplying by the first-prime and strip masses covers repeated factors in the extensions as well. [Analytic bounds, pp. 5, 8, 11, 19, principal strips and quadratic normalization](public_src/section-4/analytic-bounds.pdf#page=8)

## Principal sieve density

At modulus \(d\) each product contributes \(\mathbf1_{(d,Nm)=1}/\varphi(d)\). In the surviving product \(V_N(z_s)\) only the one-medium prime can introduce a missing factor at \(q\le z_s\), at cost \(1+1/(q-2)\). Both lower ramps are checked above the cutoff. For \(V_N(z_s)/V_N(z)\) the code multiplies the all-prime factors directly through log 10, and bounds the remaining product by \(\exp(-\sum 1/p)\) using a lower harmonic bound. Among the primes omitted because they divide \(N\), choosing the smallest eligible primes maximizes the correction under the product budget \(e^b\). An alternative upper bound for its logarithm is \((b/\log z)/(z-2)\). [Analytic bounds, pp. 2–3, §1.2 and p. 5, §1.4](public_src/section-4/analytic-bounds.pdf#page=5)

For each log-grid width, a single positive recurrence encloses the upper and lower normalized Rosser gaps for the required capacities. With a new prime of cost \(j\) and density \(g\), the accepted upper numerator is the old upper gap plus \(g\) times the lower gap at capacity \(k-j\). A rejected checked branch adds \(g\). Divide by \(1-g\). The lower update interchanges the gaps. This follows by splitting inclusion–exclusion according to presence of the largest prime. The nonnegative recurrences increase with the densities, so the all-odd-prime upper gap applies after deletions. In a bin of equal cost, enumerate chains of length \(r\). Acceptance requires every previous capacity test, and the checked \(r\)-th step requires original \(k>(r+2)j\). The first failure adds a constant. The mass of such chains is at most the elementary symmetric coefficient of degree \(r\), divided by the entire bin survival. This denominator also bounds terms which stopped inside the bin. [Analytic bounds, pp. 2–3, §1.2](public_src/section-4/analytic-bounds.pdf#page=2)

The code forms the elementary polynomial directly through log 8. For the rest, \(e_r\le G^r/r!\) with \(G\ge\sum g\), and bin survival is at least \(\exp[-G/(1-g_{\max})]\). It rounds each positive recurrence upward and each survival divisor downward. A separate exact enumeration exercised 3,744 active-prime subsets and capacity cases. Mixed levels use their own cutoff, gap, and group-specific charge before summing. Every run reconstructs rational cells and cutoffs from its pinned parameters. [Analytic bounds, p. 3, §1.2 and p. 20, §1.16](public_src/section-4/analytic-bounds.pdf#page=20)

## Additional integral and constant checks

The published prime-moment envelopes can be checked separately. In (2) the derivative residual, after removing \(x/t^4\), is \((k-1/2)t-3k/2\) for \(k=1/2,13/20\), giving the advertised signs at and above 8. Partial summation charges \((1+2/3)/25=1/15\), and the initial-bound test fits \(8\cdot10^6\). On p. 11, differentiating the normalized power-moment antiderivative gives residual sign \((c-6)d-4c\), \(d=(k+1)t\ge16\), for \(c=6,8\). The endpoint and integrated theta errors give \((1+2k/(2k+1))/25\). The initial error fits \(2e^{-(k+1)(t-8)}\). All four inverse-power coefficients of the full upper envelope are positive for the used \(J=0,4\). The all-cell computation above integrates its own two-prime convolution. [Analytic bounds, p. 2, (2), p. 5, (7), and p. 11, §1.9.2](public_src/section-4/analytic-bounds.pdf#page=11)

The paper presents a second argument for the bridge, with two lower ramps of width 0.1 and a Bonferroni multiplier. I checked the ten brackets for \(g(u)\) using degree-32/33 alternating bounds for \(\log(1+x)/(1+x/2)\) and the exact exponential-moment recurrence. For (2.6), truncating the negative-prime tail in \(B_1=\gamma+\sum_p(\log(1-1/p)+1/p)\) at 10,000 gives \(B_1\le0.26150212086880\). The following figures round upwards. They check the bridge arithmetic using the integrated explicit formula cited on p. 10. The archived bridge in the first table uses the independent Section 4 method above. [Global, p. 7, (2.6), and pp. 9–12, (2.7)–(2.8)](public_src/Global_1_2.pdf#page=10)

| Bridge quantity | Independent upper bound | Paper ceiling |
|---|---:|---:|
| Doubly continuous mass at sharp lower cutoffs | 0.16256375922170 | 0.16261851 |
| Prime-column discrepancy | 0.00109389645299 | 0.00109390 |
| Two averaged lower ramps | 0.00536801035503 | 0.00536802 |
| Switched mass before local sieve | 0.16902566602971 | 0.169081 |
| Normalized Bonferroni multiplier | 1.02806728729391 | 1.028068 |
| Switched principal mass after local sieve | 0.17376975795821 | \(0.169081\times1.028068\) |

## Reproduction

Run in this folder with python-flint 0.9.0. The cell calculation uses 144-bit Arb, exact rational geometry, directed integer grids and final principal bounds rounded up to \(10^{-14}\). The bridge uses 320-bit Arb. The scripts read pinned Git blobs as plaintext. No public verifier is imported or executed. The requested `nice -n 10` invocation produced a macOS priority-permission diagnostic in this sandbox. The cell process reported inherited niceness 5. Context7 reported its monthly quota limit. The Arb API was checked against its versioned source. [python-flint 0.9.0 Arb source](https://github.com/flintlib/python-flint/blob/0.9.0/src/flint/types/arb.pyx)

```sh
set -o pipefail
nice -n 10 ../../.venv/bin/python -B p3_inputs.py | tail -2
nice -n 10 ../../.venv/bin/python -B p3_bridge.py | tail -12
nice -n 10 ../../.venv/bin/python -B p3_cells.py | tail -6
```

The cell script also accepts `--runs 22 --first --rows` to display the exact candidate rows at the global net minimum. Each row records the two rational endpoints, level label, independently rounded principal upper bound, headroom below the public upper bound, and conditional net lower bound. The transcript checksum covers these six space-separated fields in run order with a trailing LF on each row.

The full transcript SHA-256 is `83c34d01ae8f1f7a02fc7e30f61afbf559c862525b64b4f1bb6bb3b953d4924d`.
