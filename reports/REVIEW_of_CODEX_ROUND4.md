> **Working report, not externally reviewed.** It is kept for the record. Labels such as CERTIFIED, VERIFIED and FULL PROOF DRAFT are internal AI labels, not established results. Only [`paper/main.pdf`](../paper/main.pdf) has had an external AI-assisted referee check. Nothing in this repository has had human peer review.

# Independent referee report on CODEX_ROUND4

**Overall verdict — VALID WITH FIXES.** The 110-cell bridge and the assembled prime-or-squarefree-semiprime theorem survive the audit under Dirichlet GRH. The directed replay and the independent numerical implementation both cover the full bridge and identify \([142,144]\) as the weakest cell. Correct the test provenance at line 168. The argument is an analytic proof with computational certificates. The separate Lean target in STATEMENT.md remains open.

I checked the draft against STATEMENT.md, STATUS.md, the cited Round 1–3 and P7–P9 material, and the scripts used by the relevant arguments. No PROOF*.md is present in this directory. Line numbers below refer to CODEX_ROUND4.md.

## Verdicts by claim

| Lines | Verdict | Audit finding |
|---|---|---|
| 1–16 | **VALID** | The published binary Goldbach check reaches \(\log(4\cdot10^{18})=42.8328260350\ldots>42.83\). Round 3 and Round 4 meet at 120, and P8's \(j=6\) half-line starts at 475. Both joins are closed. P7 and the stronger P8 endpoint are dispensable. [Oliveira e Silva, Herzog and Pardi](https://doi.org/10.1090/S0025-5718-2013-02787-1) |
| 18–20 | **VALID** | Common deletion and sifting leave odd complements with prime factors \(>z\). A repeated factor makes the pointwise coefficient nonpositive. The inequalities \(3Y>b\) and \(Z+3Y>b\) exclude a triple of large primes and any positive squarefree contribution with four or more factors. A triple with precisely one medium prime contributes \(1/2\). |
| 22–31 | **VALID** | Full-bin \(n,H\) give \(n/H\le e^{j/8}\), with the child cost bounding both \(p\) and \(p-1\). The head gap is scaled back to raw units. The principal-zero allowance uses outside mass \(h\). The other fees use multiplicity \(n\). The Round 1 slope, intercept and pole coefficient replayed. The contour integral before \(N^{-1/2}\) is below 300 for \(\log f\le268\). At most 517 chains at \(480/4\) each, plus the contour and trivial-zero fees, fit \(10^5\). |
| 33–42 | **VALID** | The recurrence bounds the signed aggregate of all decreasing tuples at a given depth. Their total product weight is bounded by \(H_j^n/n!\), and nonnegativity caps the downward loss in the required units. Subtraction exchanges the loss signs. The depth-six upper bound uses only the unconditional depth-seven downward cap. A missing upward child requires the whole parent cap. The deleted-prime correction preserves a valid one-sided bound whether or not the old loss is smaller than the new cap. The Round 3 capacity attribution is accurate. |
| 44–54 | **VALID** | The fine-bin lower correction follows from \(\lfloor e^x\rfloor\ge e^x(1-e^{-l})\) for a fine bin starting at \(x\ge l\). Both RH reciprocal-sum bounds follow from the cited endpoint discrepancy, with partial summation against \(e^{-u}/u\) for the second bound. The product inequalities and square-tail integration run in the indicated directions. The Round 1 sampling bound gives \(b/(3v)\) on the square tail and \(9ae^{-a/2}/(2v)\) on the combined sampling, prime-power and unit fee. [Lee–Nosal, Theorem 1.2 and Corollary 1.3](https://arxiv.org/html/2312.05628v4#S1) |
| 56–69 | **VALID** | Each genuine switched endpoint appears in two orders at weight \(1/4\). Both factors are on the plateaus, and the truncation of \(-\log(1-x)\) gives the required weight majorant. Each small prime endpoint determines its sorted factorization, giving the stated pre-sieve fee. Orthogonality gives the local Selberg model, with the sole additional possible excluded sieve prime \(q\). Positivity of the square gives the conditioning factor. |
| 71–89 | **VALID** | The exclusion factor \(T\) follows by charging primes \(>z\) to the log budget of \(N\). The Euler factor has cancelling signed first log moment, and the quarter moment bounds the truncation error of the odd harmonic sum. The explicit odd-integer tail gives the stated exponent. For the positive comparison, the Euler-factor cumulative sums dominate on each prime power. The bonus weights have the stated mean, and Markov's inequality leaves at least \(1-M/u\) for the constant contribution. |
| 91–106 | **VALID** | Summing over divisors after \(n=de\) gives the exact factor \(n=\prod_{p\mid n}(1+1/g_p)\). The inclusion-exclusion counting error is at most \(32/2=16\). Both Euler-product tails and the cancellation of the small-prime deletion factors have the right direction. The increasing initial prime segment starting at 17 maximizes the remaining deletion product subject to the even-integer product budget. |
| 108–121 | **VALID** | The two half-line measures give the advertised convolution. Stieltjes replacement costs \(D_F\epsilon(t_0)\) times the outer prime mass in the first replacement and the continuous outer mass in the second, yielding the stated sum. The derivative signs hold throughout the certified domain. The positive part of the tangent dominates the zero-extended kernel there. The exponential moments, suffix maxima and cumulative reciprocal masses give an upper principal charge with \(6b/(4v)\). |
| 123–133 | **VALID** | In a residue class modulo odd \(m\), two eligible odd primes are separated by at least \(2m\). This proves the asserted mean square including the diagonal. The Round 2 spectral envelope applies to the inherited primitive character with omissions from \(Nm\), while orthogonality averages over all characters modulo the actual least common multiple. Cauchy–Schwarz gives the two proposed charges. The odd harmonic and inverse-square-root sums give \(U\) and \(2R\) with room to spare. Each tested radius pays its own endpoint fee before minimization. |
| 135–166 | **VALID** | The driver chooses radii and subdivides by directed integer margins. Its construction gives \(Y\ge b/3+19/16\), so the optional three-large-prime branch is unreachable in the cover. Each cell starts at the preceding endpoint. The round-up helper uses the exact dyadic upper endpoint. All seven table rows, the weakest numerator and the stream digest reproduced. |
| 168 | **VALID WITH FIXES** | Write “12 Selberg weight cases and three denominator comparisons.” The denominator assertion is outside the loop over \(N\). Conditioning is tested at the first eligible \(q\) in each of the 12 cases. The grouped test shares the incoming production state and covers 64 masks and 513 states on the one six-prime bin \((e^{44/8},e^{45/8}]\). It therefore leaves a nonempty depth-seven tail to the proof. |
| 170–174 | **VALID WITH FIXES** | The public record already claims the identical conditional theorem. The narrower contribution is the different certificate for the bridge, with \((120,312.8)\) the new portion relative to the cited local rounds and P7. Treat component and combination priority as undetermined. See the source comparison below. |

I rederived the Selberg minimum by setting \(Y_r=\sum_{r\mid d}\rho_d g(d)\). Expanding \(1/g((i,j))\) over divisors gives the diagonal form \(\sum_r Y_r^2/h(r)\). The constraint is \(\sum_r\mu(r)Y_r=1\), so the minimum is \(1/G_N(R)\) by Cauchy–Schwarz, and Möbius inversion yields the displayed \(\rho_d\). For the grouped recurrence the raw cap is \(vV_N(s)/V_N(z)=V(s)\Delta_s/\Delta_z\le V(s)\). It remains valid after deleting any choices inside a bin.

For the inherited half-line, I checked P8's Boolean polynomial comparison, smooth-modulus and boundary allowances, and the use of the Bordignon–Starichkova class bound with \(r^2<y\) for \(j=6\). In \(LK_6(L)\), the difference of the ordinary and principal affine terms has positive slope, the boundary correction is constant, and the remaining losses expand into positive multiples of \(L^m e^{-cL}\) that decrease on \(L\ge475\). The one-piece command forces the \(j=6\) coefficient even at 475. [Bordignon–Starichkova, Lemmas 3 and 5](https://arxiv.org/abs/2211.08844)

## Replay and independent checks

- All four draft commands exited zero with `nice -n 10 python3 -B`. The sandbox returned `nice: setpriority: Operation not permitted`, so the scripts ran at inherited nice value 15. Round 3's 102-cell certificate and exact toy checks, the Round 1 kernel check, and P8's density and convolution diagnostics also exited zero.
- Round 4 reproduced all 110 cells and the minimum numerator `49714463778183916071945829978843350826958251048541152722161` over \(10^{62}\). SHA-256 `187f19a85b2db6f62c8bb0d3c93e51ef9d7b1c17b473815e17bd5d2aa948f717` matched. P8 replayed 16 head subsets and 65 head intervals. Its directed scalar margin at 475 was \(0.0014486167148542\) with ball radius \(5.74\cdot10^{-18}\).
- The standalone implementation below imports only the Python standard library. It re-enumerates the head supports in descending-prime order, counts odd primes with fixed-size integer segments, and rebuilds the ordinary and spectral budgets. It replaces the production tangent by a left-endpoint sum for the increasing kernel, integrating the exponential weight on each time step. It uses 3,072 Mellin-moment subintervals. It independently produced 110 positive closed cells ending at 475. At \([142,144]\), it obtained \(O=0.182667189116\), \(P=0.178609377483\), \(C=0.00354128226066\), and a margin \(0.000516529371924\) with log-time step \(1/128\). Reducing that step to \(1/512\) gave \(0.000538341470147\). These are floating-point checks of the bounds. The proof margins use the directed arithmetic.
- An additional standalone rational check solved the Selberg normal equations directly for 16 systems with \(R\in\{11,23,45,71\}\) and \(N\in\{10,42,330,6006\}\). It recovered the claimed minimum and absolute moment in each case and passed 137 individual conditioning inequalities.

## Novelty note

The Our Proof Project's November 27 deposit already states the all-even result. Its GitHub README specifies the same squarefree complement under Dirichlet GRH. I examined the pinned November 28 commit and its Section 4 source, which uses signed primitive-conductor folding and complementary smoothing over a 2,020-cell finite cover followed by an explicit linear-sieve tail. The Round 4 verifier builds its own budgets without importing those programs or tables. It retains earlier analytic ingredients and P8 uses the public comparison coordinate in its mass proof. [Zenodo v1](https://zenodo.org/records/24603388) · [Pinned commit](https://github.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/commit/d5de7d8279fa276736c7413eae9557bd59670378) · [Pinned Section 4 analytic bounds](https://raw.githubusercontent.com/Our-Proof/The-global-1-plus-2-Goldbach-conjecture/d5de7d8279fa276736c7413eae9557bd59670378/section-4/analytic-bounds.tex)

The arXiv threshold papers give \(\exp(\exp(15.85))\) under GRH and \(\exp(\exp(32.7))\) unconditionally. Hubbard's 2026 note reports \(\exp(\exp(13.375))\) using the earlier conditional argument at revised parameters. The switched Selberg-square approach already appears in the goldbach-lean blueprint, and the symmetric tangent convolution already appears in local P9. The brief arXiv, Zenodo and GitHub search did not locate this same combination of grouped decreasing tuples and the normalized first absolute Selberg-weight moment on the stated bridge. That combination is the defensible candidate contribution, with priority undetermined. [Conditional threshold](https://arxiv.org/abs/2211.08844) · [Unconditional threshold](https://arxiv.org/abs/2207.09452) · [Hubbard v4](https://hexagonmath.org/2610.00560v4) · [Switched Selberg-square blueprint](https://subfish-zhou.github.io/goldbach-lean/blueprint/chap-chen.html)

<details>
<summary>Standalone Python source for the numerical check</summary>

Run the source on standard input with the project interpreter. The last call repeats the weakest cell using the finer log-time step.

~~~python
from math import exp, log, log1p, sqrt, atan, pi, ceil, floor, expm1, prod, isqrt
from bisect import bisect_right
from functools import lru_cache
from time import monotonic

def primes(n):
    s = bytearray([1]) * (n//2+1)
    s[0] = 0
    for p in range(3,isqrt(n)+1,2):
        if s[p//2]:
            k=p*p//2
            s[k::p]=bytes(1+(len(s)-1-k)//p)
    return [2]+[2*i+1 for i in range(1,(n+1)//2) if s[i]]
ps=primes(ceil(exp(12)))
lp=[log(p) for p in ps]
def tick(x): return ceil(8*log(x)) if x>1 else 0
def err(l,r):
    e=(l*exp(-l/2)+r*exp(-r/2))/25
    return min(3*e,e+(r-l)*(l+1)*exp(-l/2)/25)
@lru_cache(maxsize=100000)
def mass(l,r):
    if l>=r: return 0.
    z=sum(1/p for p in ps[bisect_right(lp,l):bisect_right(lp,min(12,r))]) if l<12 else 0.
    if r>12:
        x=max(l,12)
        z+=log1p((r-x)/x)+err(x,r)
    return z

def fine_counts():
    lo=8*1024
    edge=[int(exp(k/1024)) for k in range(lo,165*128+1)]
    # Count odd candidate indices intersecting the fine bins using fixed-size segments.
    pos=[(e+1)//2 for e in edge]
    count=[0]*(len(pos)-1)
    i=0
    for left in range(pos[0],pos[-1],1<<22):
        right=min(pos[-1],left+(1<<22))
        odd=bytearray([1])*(right-left)
        for p in ps[1:]:
            j=p*p//2
            if j>=right: break
            j+=max(0,(left-j+p-1)//p)*p
            if j<right: odd[j-left::p]=bytes(1+(right-1-j)//p)
        while i<len(count) and pos[i]<right:
            ll=max(left,pos[i])-left
            rr=min(right,pos[i+1])-left
            count[i]+=odd.count(1,ll,rr)
            if pos[i+1]>right: break
            i+=1
    return {j:sum(count[k]/edge[k] for k in range((j-65)*128,(j-64)*128)) for j in range(65,166)}

def head():
    hp=[p for p in ps if 2<p<=47]
    size=2**len(hp)
    result=[[],[]]
    info=[(1,1,1,0)]
    for p in hp:
        info += [(n*p,phi*(p-1),non*(p-2),par+1) for n,phi,non,par in info]
    vv=prod((p-2)/(p-1) for p in hp)
    for parity in range(2):
        need=[]
        for mask in range(size):
            score=used=0
            sign=parity
            for i,p in reversed(list(enumerate(hp))):
                if mask>>i&1:
                    j=tick(p)
                    score=max(score,used+(j if sign else 3*j+1))
                    used+=j
                    sign^=1
            need.append(score)
        den=info[-1][1]
        ticks=[tick(n) for n,_,_,_ in info]
        for c in range(0,193,4):
            if parity and c<tick(47): continue
            coeff=[(-1)**par*(den//ph) if need[i]<=c else 0 for i,(_,ph,_,par) in enumerate(info)]
            for i in range(len(hp)):
                bit=1<<i
                for m in range(size):
                    if not m&bit: coeff[m]+=coeff[m|bit]
            absolute=[abs(c)*non for c,(_,_,non,_) in zip(coeff,info)]
            result[parity].append((abs(coeff[0]/den-vv),sum(absolute)/den,sum(c*j for c,j in zip(absolute,ticks))/den))
    return result
start=monotonic()
hd=head()
fine=fine_counts()
print('independent prime count and head ready, seconds',round(monotonic()-start,1),flush=True)
hp=[p for p in ps if 2<p<=exp(5.5)]
vlo=[0.] * 45; vhi=vlo.copy()
vlo[44]=vhi[44]=prod((p-2)/(p-1) for p in hp)
hh=[0.] * 45
for j in range(45,1291):
    l,r=(j-1)/8,j/8
    if j<=64:
        h=k=sum(1/(p-1) for p in ps[bisect_right(lp,l):bisect_right(lp,r)])
    elif j<=165:
        h=fine[j]
        k=h*exp(-1/1024)*(-expm1(-l))
    else:
        center=log1p((r-l)/l)
        error=err(l,r)
        k=max(0,center-error)
        h=(center+error)/(-expm1(-l))
    hh.append(h)
    vlo.append(vlo[-1]*exp(-h/(1-1/expm1(l))))
    vhi.append(vhi[-1]*exp(-k))

def ord_budget(a,b,z,y):
    last=int(4*a+32)
    small=6*exp(-a/2)
    states=[[min(g+small*(exp(k/8)*((max(0,.254602*k/8-.09378)+1e5*exp(-a/2))*m+.254602*t/8)+7*m/12) for g,m,t in opt) for k in range(last+1)] for opt in hd]
    up,dn=states
    v=1.
    for p in hp:
        old,v=v,v*(p-2)/(p-1)
        if p<=47: continue
        j=tick(p)
        up,dn=([x+min(old,dn[k+j] if k+j<=last else old)/(p-1) for k,x in enumerate(up)],
              [min(v,x+up[k+j]/(p-1)) if k+j<=last else v for k,x in enumerate(dn)])
    for j in range(45,round(8*z)+1):
        power=[1.]
        for d in range(1,8): power.append(power[-1]*hh[j]/d)
        prev=vhi[j-1]
        u=[power[6]*x+power[7]*prev for x in up]
        d=[power[6]*prev]*(last+1)
        for depth in reversed(range(6)):
            m=power[depth]
            cap=m*prev if depth else vhi[j]
            u,d=([m*x+(d[i+j] if i+j<=last else power[depth+1]*prev) for i,x in enumerate(up)],
                 [min(cap,m*x+u[i+j]) if i+j<=last else cap for i,x in enumerate(dn)])
        up,dn=u,d
    v=vlo[round(8*z)]
    return 1-dn[0]/v-sum(hh[j]*(1+up[j]/v) for j in range(round(8*z)+1,round(8*y)+1))/2-b/(3*v)*exp(-z)*(1/z+6*z*exp(-z/2)/25)-9*a/(2*v)*exp(-a/2)

def affine_count(radius):
    best=None
    for alpha in [.75,1,1.25,1.5]:
        s=alpha+.5
        vals=[(n**-s,log(n)) for n in range(1,257)]
        z=sum(x for x,_ in vals)+257**(1-s)/(s-1)
        dz=sum(x*l for x,l in vals)+256**(1-s)*(log(256)/(s-1)+1/(s-1)**2)
        g=max(0,2*(dz/z-sum(2*log(p)/(p**(2*s)-1) for p in ps[:31]))+1/(3*s*s)-log(2*pi))
        v=(alpha*alpha+radius*radius)/(2*alpha)
        opts=[(v,v*g)]
        for c in [.5,1,2,4,8]:
            e=c*alpha
            v=(radius+e)/(atan(e/alpha)+atan((2*radius+e)/alpha))
            opts.append((v,v*(g+log1p((radius+e)/8))))
        cand=min(opts,key=lambda x:14*x[0]+x[1])
        if best is None or 14*cand[0]+cand[1]<14*best[0]+best[1]: best=cand
    return best
affine_count=lru_cache(None)(affine_count)
def spec(lo,hi,b):
    left,right=lo-.01,hi+.8
    area=log(hi/lo)-left/.01*log(lo/left)+right/.8*log(right/hi)
    ms=(1/lo,1/lo-1/hi,1/hi)
    vs=(2/(.01*left),2/lo**2,2*right/(.8*hi**2))
    x=0.
    end=65536.
    height=area
    h0=h1=0.
    while x<end:
        x=min(end,x+max(.05,x/16))
        nxt=min(area,sum(min(m,v/x) for m,v in zip(ms,vs))/x) if x<end else 0.
        slope,inter=affine_count(x)
        h0+=(height-nxt)*inter
        h1+=(height-nxt)*slope
        height=nxt
    s=1.5
    qsum=sum(n**-s for n in range(1,257))+257**(1-s)/(s-1)
    dsum=sum(log(n)*n**-s for n in range(1,257))+256**(1-s)*(log(256)/(s-1)+1/(s-1)**2)
    g=max(0,2*(dsum/qsum-sum(2*log(p)/(p**(2*s)-1) for p in ps[:31]))+1/(3*s*s)-log(2*pi))
    extra=8*sum(vs)/end
    h1+=extra;h0+=extra*(g+log(4*end))
    powers=.5*mass(left/2,right/2)
    for k in range(3,25):
        x=max(left/k,log(2))
        powers+=(exp(-x*k/2)+exp((1-k/2)*x)/(k/2-1))/k
    powers+=(1+2/(25/2-1))*2**(-25/2)/(25*(1-1/sqrt(2)))
    omit=exp(-left/2)/left
    return h0+area*exp(-left/2)/(1-exp(-2*left))+powers+b*omit,h1+omit,h1

def moments():
    # Different mesh, still integrates each logarithmic moment against a step majorant.
    sums=[0.]*3
    prev=[0.]*3
    for i in range(3072):
        l=i/3072;r=(i+1)/3072
        d=64*(1-r)**2
        h=16/(pi*sqrt((d+9*l*l)*(d+25*l*l)))
        s=log(4/r)
        now=[r,r*(s+1),r*(s*s+2*s+2)]
        sums=[x+h*(a-b) for x,a,b in zip(sums,now,prev)]
        prev=now
    return sums
m0,m1,m2=moments()
L0=prod(1+1/(p*(p-2)) for p in ps if 2<p<=3000)
M=sum(log(p)/(p-1)**2 for p in ps if 2<p<=3000)
E=prod(1+(2*p**.25+sqrt(p))/(p*(p-2)) for p in ps if 2<p<=3000)*exp(1.001*(4/(3*2999**.75)+1/sqrt(2999)))
B0=prod(1+2/(p*(p-2)) for p in ps if 2<p<=997)*exp(1/997)
B1=prod(1+2/((p-2)*sqrt(p)) for p in ps if 2<p<=997)*exp(2*997/(995*sqrt(997)))
delta=prod(1-1/p for p in ps if 2<p<=13)

def angular(s,y,b,mesh):
    t0=y-.01;limit=s-2*t0
    if limit<=0:return 0.
    total=0.;left=0.
    while left<limit:
        right=min(left+mesh,limit)
        w=s-left
        kval=2*log1p((w-2*t0)/t0)/w
        def cumulative(k): return exp(-k*left)*(-expm1(-k*(right-left)))/k
        terms=[cumulative(k) for k in range(2,8)]
        total+=kval*(terms[0]-terms[1]-sum((terms[j]-terms[j+1])/(b*j) for j in range(1,5)))
        left=right
    eps=3*t0*exp(-t0/2)/25
    return total+2*(4/27)*(2+25/(12*b))*eps*(log1p(limit/t0)+eps)

def switch(a,b,z,y,mesh):
    v=vlo[round(8*z)]
    T=exp(b/(z*(exp(z)-2)))
    D17=1.;cost=log(2)
    for p in ps:
        if p<17:continue
        cost+=log(p)
        if cost>b:break
        D17*=(p-1)/(p-2)
    t=b-2*y;l=z
    total=[0.,0.,0.];radii=[]
    while l<t:
        r=min(t,l+max(4,a/12))
        top=b-l-y+.01
        x=l
        heights=[]
        while x<r:
            yq=min(x+.125,r)
            heights.append((yq,angular(b-x,y,b,mesh)))
            x=yq
        height=0.;triple=0.
        for x,h in reversed(heights):
            triple+=max(0,h-height)*mass(l,x)
            height=max(height,h)
        hq=mass(l,r);bq=hq*(exp(r)-exp(l))/2
        hs=mass(y-.01,top+.8);bs=hs*(exp(top+.8)-exp(y-.01))/2
        c,d,s=spec(y,top,b)
        best=None
        for i in range(8,81,2):
            u=a/4-i/8
            R=exp(u)
            G=max(L0*(u+.5772156649015329+log(2))/2-2*E*exp(-u/4),L0*(u-M)*(1+2*(1-log(3)/2)/u)/2)
            P=6*b/(4*v)*triple*T/G*(1+1/(exp(l)-2) if u>l else 1)
            S2=min(((R+1)/2)**2, (R*(B0/2+16*B1/(delta*sqrt(R)))/G)**2*D17*T)
            C=c+2*d*u
            J1=C*m0+s*m1;J2=C*C*m0+2*C*s*m1+s*s*m2
            C=6*a*exp(-a/2)/(4*v)*min(J2*(sqrt(hq)*S2+2*R*sqrt(bq)),
                J1*(sqrt(hq*hs)*S2+2*R*(sqrt(hq*bs)+sqrt(bq*hs))+(1+u/2)**3*sqrt(bq*bs)))
            End=6*b*exp(2*(u-a))/v
            data=(P+C+End,P,C,End,u)
            if best is None or data<best:best=data
        _,P,C,End,u=best
        total=[x+y for x,y in zip(total,[P,C,End])]
        radii.append(u)
        l=r
    return total,radii

def cell(a,b,mesh):
    z=floor(8*.093*a+.5)/8
    y=floor(8*(b/3+1.25)+.5)/8
    o=ord_budget(a,b,z,y)
    budgets,radii=switch(a,b,z,y,mesh)
    return o,*budgets,o-sum(budgets),radii

ranges=((120,140,1),(140,160,2),(160,200,2),(200,250,3),(250,325,4),(325,400,6),(400,475,8))
ord_budget=lru_cache(None)(ord_budget)
def verified(a,b):
    m=cell(a,b,1/16)[4]
    if m<.001:
        m=cell(a,b,1/128)[4]
    if m>0:
        return [(a,b,m)]
    assert b-a>1/8
    t=(a+b)/2
    return verified(a,t)+verified(t,b)
actual=120
all_rows=[]
for lo,hi,step in ranges:
    cells=[]
    for a in range(lo,hi,step):
        cells.extend(verified(a,min(a+step,hi)))
    for a,b,m in cells:
        assert a==actual and m>0
        actual=b
    all_rows.extend(cells)
    print('standalone range',lo,hi,len(cells),min(cells,key=lambda row:row[2]),'seconds',round(monotonic()-start,1),flush=True)
print('independent total',len(all_rows),min(all_rows,key=lambda row:row[2]),'last',actual,flush=True)

vals = cell(142, 144, 1/512)
print('weakest finer mesh', *vals, flush=True)
~~~

</details>
