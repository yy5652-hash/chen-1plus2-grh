"""Positive interval recurrence for stopped inclusion--exclusion."""
from bisect import bisect_right
from math import comb
from p2_inputs import A, S, Q, ceiling, down, ex, exp_floor


def divup(n,d):
    return -(-n//d)


def last_threshold(r, parity, j):
    """Least budget for r arrivals of equal cost, checked at steps parity,parity+2,... (0-based)."""
    last = r-1 if (r-1)%2 == parity else r-2
    return max(r*j, (last+3)*j+1 if last >= 0 else 0)


class Rosser:
    def __init__(self,table,h,cap):
        self.table,self.h,self.cap = table,h,cap
        self.gaps = [[0]*(cap+1) for _ in range(2)]
        self.count = [[1]*(cap+1) for _ in range(2)]
        self.volume = S
        self.index = 0

    def advance(self,z):
        while self.index < z:
            self.index += 1
            j = self.index
            u,v = (j-1)*self.h,j*self.h
            n,m = self.table.bin(u,v)
            if not n:
                continue
            small = self.table.small
            left = bisect_right(small,exp_floor(u)) if u <= 10 else len(small)
            right = bisect_right(small,exp_floor(v)) if v <= 10 else len(small)
            known = small[left:right]
            # Single-prime transitions eliminate the within-bin overestimate for the very first primes.
            for p in known:
                if p > 97:
                    break
                g = divup(S,p-1)
                self.update(j,1,[S,g],S*(p-2)//(p-1))
                m -= g
                n -= 1
            if not n:
                continue
            known = [p for p in known if p>97]
            max_r = min(self.cap//j+1,n)
            exact = [S] + [0]*min(max_r,len(known))
            surv = S
            for i,p in enumerate(known,1):
                for r in range(min(i,len(exact)-1),0,-1):
                    exact[r] += divup(exact[r-1],p-1)
                surv = surv*(p-2)//(p-1)
                m -= divup(S,p-1)
            nr = n - len(known)
            if nr:
                assert m>0
                maxg = min(A(1)/8191,ex(-u)/(1-ex(-u)) if u else A(1))
                surv = down(A(surv)*(-A(m)/S/(1-maxg)).exp())
                rest = [S]
                for r in range(1,min(max_r,nr)+1):
                    rest.append(divup(rest[-1]*m,S*r))
                coeff = [divup(sum(exact[i]*rest[r-i] for i in range(
                    max(0,r-len(rest)+1),min(r,len(exact)-1)+1)),S) for r in range(max_r+1)]
            else:
                assert m == 0
                coeff = exact
            self.update(j,n,coeff,surv)

    def update(self,j,n,coeff,surv):
        length = self.cap+1
        gnew = [row.copy() for row in self.gaps]
        cnew = [row.copy() for row in self.count]
        for r,e in enumerate(coeff[1:],1):
            shift = r*j
            choices = comb(n,r) if shift < length else 0
            for parity in (0,1):
                first = last_threshold(r,parity,j)
                other = parity^(r%2)
                gs,cs = gnew[parity],cnew[parity]
                og,oc = self.gaps[other],self.count[other]
                for k in range(first,length):
                    gs[k] += (e*og[k-shift]+S-1)//S
                    cs[k] += choices*oc[k-shift]
                if (r-1)%2 == parity:
                    begin = last_threshold(r-1,parity,j) if r>1 else 0
                    for k in range(begin,min(length,first)):
                        gs[k] += e
        self.volume = self.volume*surv//S
        self.gaps = [[divup(t*S,surv) for t in row] for row in gnew]
        self.count = cnew


class Folded:
    """Exact signed coefficients on a fixed small head, positive outer-prefix recursion."""
    def __init__(self,table,h,cap,primitive,head_length=12):
        from math import prod
        self.table,self.h,self.cap=table,h,cap
        self.head=table.small[:head_length]
        costs=[1]*head_length
        for i,p in enumerate(self.head):
            while exp_floor(costs[i]*h)<p:
                costs[i]+=1
        self.end=costs[-1]
        self.index=self.end-1
        self.den=prod(p-1 for p in self.head)
        n=1<<head_length
        weight=[1]*n
        degree=[0]*n
        data=[[] for _ in range(2)]
        phi=[1]*n
        for mask in range(n):
            ps=[i for i in reversed(range(head_length)) if mask&(1<<i)]
            phi[mask]=prod(self.head[i]-1 for i in ps)
            weight[mask]=prod(self.head[i]-2 for i in ps) if primitive else phi[mask]
            degree[mask]=sum(costs[i] for i in ps)
            for side in (0,1):
                spent=0
                required=0
                for depth,i in enumerate(ps):
                    j=costs[i]
                    required=max(required,spent+(3*j+1 if depth%2==side else j))
                    spent+=j
                if required<=cap:
                    data[side].append((required,mask,(-1)**len(ps)*(self.den//phi[mask])))
        self.count,self.degree=[],[]
        for side in (0,1):
            changes=sorted(data[side])
            signed=[0]*n
            size=moment=position=0
            sizes,degrees=[],[]
            for k in range(cap+1):
                while position<len(changes) and changes[position][0]==k:
                    _,mask,delta=changes[position]
                    sub=mask
                    while True:
                        change=(abs(signed[sub]+delta)-abs(signed[sub]))*weight[sub]
                        signed[sub]+=delta
                        size+=change
                        moment+=change*degree[sub]
                        if not sub:
                            break
                        sub=(sub-1)&mask
                    position+=1
                sizes.append(size)
                degrees.append(moment)
            self.count.append(sizes)
            self.degree.append(degrees)

    def advance(self,z):
        while self.index<z:
            self.index+=1
            j=self.index
            n,_=self.table.bin((j-1)*self.h,j*self.h)
            if j==self.end:
                n-=sum(exp_floor((j-1)*self.h)<p for p in self.head)
            assert n>=0
            if not n:
                continue
            cs=[r.copy() for r in self.count]
            ds=[r.copy() for r in self.degree]
            for r in range(1,min(n,self.cap//j)+1):
                choose=comb(n,r)
                shift=r*j
                for side in (0,1):
                    old=self.count[side^(r%2)]
                    od=self.degree[side^(r%2)]
                    count,degree=cs[side],ds[side]
                    for k in range(last_threshold(r,side,j),self.cap+1):
                        count[k]+=choose*old[k-shift]
                        degree[k]+=choose*(od[k-shift]+shift*old[k-shift])
            self.count,self.degree=cs,ds
