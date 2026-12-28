"""Independent, exact-integer checks for the accompanying research note.

Run with Python 3.10+ without -O. No third-party packages are needed.
Small examples check identities, not asymptotic bounds or novelty.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from heapq import heapify, heappop, heappush
from itertools import permutations, product
from math import isqrt
from random import Random


def exponents():
    # P^2 costs B^(1+1/6); the endpoint total costs m^(4+3/2) B^(-1/2).
    p2, zm, zb = 1+F(1,6), 4+F(3,2), -F(1,2)
    bm, bb = 2*zm/3, (p2+2*zb)/3
    assert (bm,bb) == (F(11,3), F(1,18))
    bounds = (bm/(1-bb), 1/(1-p2/2), zm/(1-zb), 1+F(8,3))
    assert bounds == (F(66,17),F(12,5),F(11,3),F(11,3))
    power = 6/(7+max(bounds))
    assert power == F(102,185)
    assert power-F(6,11)==F(12,2035)
    assert power-F(136,249)==F(238,46065)
    assert power < F(3,5)
    print("B powers:", *bounds, "  Factorial power:", power)


def run(p, X, C, Y):
    X,C,Y = map(set, (X,C,Y))
    m = max(map(len,(X,C,Y)))
    def g(c,x):
        return (c+c*c*x)%p

    def affine(tau):
        c,b,a=tau
        k=a*a*pow(b,-2,p)%p
        return k*c*c%p,(a+k*(c-b))%p

    # Direct enumeration of ordinary walks by their ordered triples of labels.
    l,r=defaultdict(list),defaultdict(list)
    for x,c in product(X,C):
        y=g(c,x)
        if y in Y:
            l[x].append((c,y))
            r[y].append((c,x))
    N=sum(map(len,l.values()))
    t=Counter()
    for x in X:
        for c,u in l[x]:
            for b,w in r[u]:
                for a,z in l[w]:
                    tau=c,b,a
                    t[tau]+=1
                    k,q=affine(tau)
                    assert (k*x+q)%p==z
    T=sum(t.values())
    assert 32*m*m*T>=N**3

    # Construct the other graph independently; vertices carry a side bit.
    adj=defaultdict(list)
    edges=[]
    for x,x1 in permutations(X,2):
        v=(0,x,x1)
        for c in C:
            y,y1=g(c,x),g(c,x1)
            if y not in Y or y1 not in Y:
                continue
            assert y!=y1
            w=(1,y,y1)
            i=len(edges)
            edges.append((v,w,c))
            adj[v].append((w,i,c))
            adj[w].append((v,i,c))
    deg={v:len(es) for v,es in adj.items()}
    B=sum(deg[v]*deg[w] for v,w,_ in edges)
    assert B==sum(q*(q-1) for q in t.values())
    assert T*T<=m**3*(2*B+m**3)
    if not B:
        return 0,0,0,0

    # Greedy removal and assignment of the middle edges.
    heap=[(d,v) for v,d in deg.items()]
    heapify(heap)
    rem=deg.copy()
    owner={}
    while heap:
        n,v=heappop(heap)
        if rem.get(v)!=n:
            continue
        del rem[v]
        for w,i,_ in adj[v]:
            if w in rem:
                assert i not in owner
                owner[i]=v
                rem[w]-=1
                heappush(heap,(rem[w],w))
    f=Counter(owner.values())
    D=max(f.values())
    assert sum(f.values())==len(edges)
    P={v:sum(f[w] for w,_,_ in adj[v]) for v in adj}

    # Integral form of t >= (1/2) sqrt(B/m^3).
    keep={tau for tau,k in t.items() if 4*k*k*m**3>=B}
    maps={affine(tau) for tau in keep}
    Z=defaultdict(set)
    upper=0
    for k,q in maps:
        starts=[x for x in X if (k*x+q)%p in Y]
        s=len(starts)
        assert 4*s*s*m**3>=B
        upper+=s*(s-1)
        for x,x1 in permutations(starts,2):
            v=(0,x,x1)
            z=(1,(k*x+q)%p,(k*x1+q)%p)
            Z[v].add(z)
            Z[z].add(v)
    for side in (0,1):
        assert sum(len(z) for v,z in Z.items() if v[0]==side)<=upper
        assert sum(P[v]**2 for v in adj if v[0]==side)<=D*B
        assert sum(deg[v]*P[v] for v in adj if v[0]==side)<=B

    # Count from each side using the direction chosen by the middle edge.
    # Each retained walk must land in Z[v]. Check the factor 2 per last edge.
    counts=Counter()
    light=back=0
    directions=[0,0]
    for v in adj:
        prefixes=Counter()
        used=Counter()
        for w,i,c in adj[v]:
            for u,j,b in adj[w]:
                if b!=c:
                    prefixes[u]+=1
                if owner[j]!=w:
                    continue
                for z,k,a in adj[u]:
                    tau=(c,b,a) if v[0]==0 else (a,b,c)
                    counts[tau]+=1
                    if tau not in keep:
                        light+=1
                    elif c==b or b==a:
                        back+=1
                    else:
                        directions[v[0]]+=1
                        assert z in Z[v]
                        used[u,k]+=1
        assert max(prefixes.values(),default=0)<=2
        assert max(used.values(),default=0)<=2
    assert counts==Counter({tau:q*(q-1) for tau,q in t.items()})
    assert 4*light<=B
    assert back<=sum(d*d for d in deg.values())<=2*m*len(edges)
    assert light+back+sum(directions)==B
    return B,*directions,light


def main():
    exponents()
    rnd=Random(478)
    cases=0
    totals=[0]*4
    for p in range(3,38,2):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):
            continue
        Fp=list(range(p))
        factorial=[1]
        for i in range(1,p):
            factorial.append(factorial[-1]*i%p)
        data=[]
        for lo,hi in [(1,p),(1,max(p//2,2)),(max(1,p//3),p)]:
            A=set(factorial[lo:hi])
            X={pow(t,-1,p) for t in A}
            injected={(pow(factorial[n],-1,p),factorial[n+1]) for n in range(lo,hi-2)}
            assert len(injected)==max(0,hi-lo-2)
            assert all((c+c*c*x)%p in A for x,c in injected)
            data.append((X,A,A))
        for _ in range(5):
            k=min(9,p-1)
            data.append((rnd.sample(Fp,k),rnd.sample(Fp[1:],k),rnd.sample(Fp,k)))
        for X,C,Y in data:
            check=run(p,X,C,Y)
            totals=[a+b for a,b in zip(totals,check)]
            cases+=1
    assert all(totals)
    print("Cases:",cases,"  Total paired walks:",totals[0])
    print("Retained forward/reverse:",*totals[1:3],"  Below threshold:",totals[3])
    print("All checks passed.")


if __name__=="__main__":
    main()
