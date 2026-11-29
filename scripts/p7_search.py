"""Optional deterministic local parameter search; only p7_cover.py certifies a row."""
from functools import lru_cache
import sys

from p7_cover import Row, R, auxiliary, budget, support_budget

SEED = (.09128,.31332,.48191,.4796,.45991,1.61,.226,.02,.025)
STEPS = (.0015,.0015,.0008,.0008,.0012,.12,.004,.008,.009)


def search(start, seed=SEED, iterations=200):
    L=R(start)

    @lru_cache(maxsize=256)
    def support(a,b,t1,t2,slope,rise):
        return support_budget(L,Row(a,b,t1,t2,".46","1.4",".228",slope,rise),80,third=False)

    def evaluate(x):
        row=Row(*(format(t,".8f") for t in x))
        try:
            auxiliary(L,row)
            value=budget(L,row,support(row.a,row.b,row.t1,row.t2,row.slope,row.rise))[-1]
            return float(value.mid()),tuple(x)
        except (AssertionError,ValueError,OverflowError):
            return -1e20,tuple(x)

    simplex=[evaluate(seed)]
    for j,step in enumerate(STEPS):
        point=list(seed)
        point[j]+=step
        simplex.append(evaluate(point))
    for _ in range(iterations):
        simplex.sort(reverse=True)
        worst_score,worst=simplex[-1]
        centroid=tuple(sum(row[1][i] for row in simplex[:-1])/len(seed)
                       for i in range(len(seed)))
        def probe(factor):
            return evaluate(tuple(a+factor*(a-b) for a,b in zip(centroid,worst)))
        reflected=probe(1)
        if reflected[0] > simplex[0][0]:
            simplex[-1]=max(reflected,probe(2))
        elif reflected[0] > simplex[-2][0]:
            simplex[-1]=reflected
        else:
            contracted=probe(.5 if reflected[0]>worst_score else -.5)
            if contracted[0]>max(worst_score,reflected[0]):
                simplex[-1]=contracted
            else:
                best=simplex[0][1]
                simplex[1:]=[evaluate(tuple((a+b)/2 for a,b in zip(best,row[1])))
                             for row in simplex[1:]]
    score,point=max(simplex)
    print("search L",start,"coarse margin",round(score,8),"candidate",
          *(format(t,".8f") for t in point),flush=True)
    return point


if __name__=="__main__":
    seed=SEED
    for start in sys.argv[1:] or ["325","320","313"]:
        seed=search(start,seed)
