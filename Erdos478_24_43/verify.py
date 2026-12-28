"""Exact checks for Erdos478_24_43.tex. Python >= 3.10, no third-party packages.

Checks finite identities on small sets, NOT the asymptotic theorems.
The diagnostic cutoffs in check_graph are chosen to exercise both sides of
the threshold. They do not assume the asymptotic size conditions on m and p.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
from random import Random


def powers():
    one = F(1)
    U_break = F(3, 19)
    assert (5-U_break)/23 == (9-U_break)/42 == F(4, 19)
    # On either interval R's exponent is affine. Each exponent from (19)
    # is a maximum of affine functions. It suffices to check the endpoints
    # for the upper bound in (22), whose target is affine on that interval.
    for u in (F(0), U_break, F(5, 24)):
        r = min((5-u)/23, (9-u)/42)
        D, d, K = 1-3*r, 1-4*r, 2-9*r
        assert 3+3*D == 4+K
        assert F(5, 24) <= r <= F(3, 14)
        assert F(1, 14) <= K <= F(1, 8)
        assert D >= F(5,14) and D >= 2*K and 4*K >= r >= u
        assert D == (one+3*d)/4
        A = [F(0)]
        for _ in range(4):
            A.append(max(2*A[-1]-K, A[-1]-D))
        assert A[1] <= -K and A[2] <= -3*K
        assert A[3] <= min(-F(1,2), -r-3*K) and A[4] <= -F(6,7)
        exps = [2*u]+[u+(i+1)*r+A[i] for i in range(4)]+[1+A[4]]
        assert exps[2]-3*d == u+23*r-5
        assert u+3*r-3*K-3*d == u+42*r-9
        assert max(exps) == 3*d
        print("u =", u, "  R exponent =", r, "  terms in (22) after m^4:", *exps)
        if u == F(5,24):
            assert exps == [F(5,12),F(5,12),F(1,2),F(11,24),F(7,24),-F(1,8)]
    b = [F(1,32), F(1,8), F(3,8), F(7,8)]
    assert all(0 < 2*x < y < 1 for x,y in zip(b,b[1:]))
    assert F(10000,64**3) < F(1,8)
    assert F(6*5*4*3,6**4) >= F(1,4) > F(60,10000)
    assert 2-F(5,23) < 2-F(9,42) == F(25,14)
    assert 2-F(3,23) == F(43,23) and 2-F(7,42) == F(77,42)
    branches = [(F(1),F(24,43)), (F(35,34),F(19,34)), (F(28,25),F(14,25))]
    for i,(p,y) in enumerate(branches):
        ex = [(23+p)/43,(42+p)/77,F(14,25)]
        assert min(ex) == y == ex[i]
        if i:
            assert ex[i-1] == y
    assert F(24,43)-F(102,185) == F(54,7955)
    beta = (F(17,8)-F(1,77))/(F(7,4)+F(42,77))
    assert F(25,28)<beta==F(1301,1414)<F(34,35)
    assert beta < F(187,202)
    print("Full interval 24/43. Gain 54/7955. Six factorials:", beta)


def falling(n,k):
    return prod(n-i for i in range(k))


def factorial_intervals():
    counts = Counter()
    for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61):
        f = [1]
        for x in range(1,p):
            f.append(f[-1]*x%p)
        for l in range(1,p):
            for h in range(l,p):
                pairs = {(pow(f[n],-1,p), f[n+1]) for n in range(l,h-1)}
                assert len(pairs)==max(0,h-l-1)
                for x,c in pairs:
                    n = x*c%p-1
                    assert l<=n<=h-2 and (c+c*c*x)%p==f[n+2]
                counts['intervals'] += 1
                counts['positions'] += len(pairs)
    print('Factorial intervals:', counts['intervals'], 'injected positions:', counts['positions'])


def check_graph(p,X,Y,dom,mode,totals):
    H = len(next(iter(dom.values())))
    assert all(len(xs)==H for xs in dom.values())
    m = max(len(X),len(Y),len(dom))
    M = m**3
    r = len(dom)
    def g(c,x):
        return (c+c*c*x)%p
    def shape(v):
        side,t = v
        a,b,*rest = t
        return tuple((x-a)*pow(b-a,-1,p)%p for x in rest)
    def ell(v,w):
        i,t = v
        j,s = w
        a=(s[1]-s[0])*pow(t[1]-t[0],-1,p)%p
        b=(s[0]-a*t[0])%p
        assert a and all((a*x+b-y)%p==0 for x,y in zip(t,s))
        return i,j,a,b
    def pairs(vertices):
        parts=defaultdict(list)
        for v in vertices:
            parts[shape(v)].append(v)
        for vs in parts.values():
            yield from product(vs,repeat=2)
    def triples_or_quads(k):
        return {(i,t) for i,A in enumerate((X,Y)) for t in permutations(A,k)}
    def edgelist(k):
        edges=[]
        for c,xs in dom.items():
            for t in permutations(xs,k):
                v=(0,t)
                w=(1,tuple(g(c,x) for x in t))
                assert shape(v)==shape(w)
                assert ell(v,w)==(0,1,c*c%p,c)
                edges.append((v,w,c))
        assert len(edges)==r*falling(H,k)==len({(v,w) for v,w,_ in edges})
        return edges
    V=triples_or_quads(3)
    E=edgelist(3)
    E4=edgelist(4)
    # Verify the point-line representation and uniqueness for each shape and class.
    square={x*x%p for x in range(1,p)}
    nonsq=min(set(range(1,p))-square)
    roots={}
    for v in V:
        side,(a,b,_)=v
        k=1 if (a-b)%p in square else nonsq
        t=next(x for x in range(1,p) if (k*x*x-a+b)%p==0)
        roots[v]=(k,t)
    pts=set()
    lines=set()
    for v in V:
        side,(a,b,_)=v
        k,t=roots[v]
        if side:
            pts.add((shape(v),k,t,a*pow(t,-1,p)%p))
        else:
            for sign in (-1,1):
                lines.add((shape(v),k,a*pow(t,-2,p)%p,sign*pow(t,-1,p)%p))
    assert len(pts)==falling(len(Y),3) and len(lines)==2*falling(len(X),3)
    for v,w,c in E:
        k,t=roots[v]
        l,s=roots[w]
        assert k==l
        sign=(c*t*pow(s,-1,p))%p
        assert sign in (1,p-1)
        assert (w[1][0]*pow(s,-1,p)-v[1][0]*s*pow(t,-2,p)-sign*pow(t,-1,p))%p==0
    W0=Counter(ell(v,w) for v,w in pairs(V))
    eq=Counter()
    pair_count=0
    for i,j,a,b in product(range(2),range(2),range(1,p),range(p)):
        A,B=(X,Y)[i],(X,Y)[j]
        t=sum((a*x+b)%p in B for x in A)
        pair_count+=falling(t,2)
        if t>=3:
            eq[i,j,a,b]=falling(t,3)
    assert W0==eq and pair_count==(falling(len(X),2)+falling(len(Y),2))**2

    # Finite-scale version of the deletion, orientation, and transition argument.
    # t and h below are cutoffs for W itself, not for its cube root sigma.
    t,h,scale=[(7,18,F(1,4)),(13,30,F(1,3)),(25,48,F(1,2))][mode]
    z0=Counter(v for v,w in pairs(V) if W0[ell(v,w)]>=t)
    A=max(1,sum(z0.values()))
    cost={v:F(1)+F(M*z0[v],A) for v in V}
    adj={v:{} for v in V}
    for v,w,c in E:
        adj[v][w]=adj[w][v]=c
    live=V.copy()
    while True:
        batch={v for v in live if len(adj[v])<scale*cost[v]}
        if not batch:
            break
        live-=batch
        for v in batch:
            for w in list(adj[v]):
                del adj[w][v]
            del adj[v]
    lost=len(E)-sum(map(len,adj.values()))//2
    assert lost<=3*M*scale
    W=Counter(ell(v,w) for v,w in pairs(live))
    assert all(w<=W0[L] for L,w in W.items())
    z=Counter(v for v,w in pairs(live) if W[ell(v,w)]>=t)
    assert all(z[v]<=z0[v] for v in live)
    mass=sum(val for val in W.values() if val>=h)
    oriented=0
    low=high=F(0)
    used=Counter()
    low_by=Counter()
    deltas=Counter()
    for v,w in pairs(live):
        L=ell(v,w)
        if W[L]<h or cost[w]<cost[v]:
            continue
        oriented+=1
        i,j,a,b=L
        d=len(adj[w])
        assert d>=scale*cost[v]
        for y,c in adj[w].items():
            L2=ell(v,y)
            if j==0:
                expected=(i,1,c*c*a%p,g(c,b))
            else:
                expected=(i,0,a*pow(c,-2,p)%p,(b-c)*pow(c,-2,p)%p)
            assert expected==L2
            if W[L2]<t:
                low+=F(1,d)
                low_by[L,c]+=1
                assert low_by[L,c]<=W[L2]
            else:
                high+=F(1,d)
                used[v,w,y]+=1
                deltas[v]+=1
    assert low+high==oriented and 2*oriented>=mass
    assert low<=F(m*t*mass,h)/scale
    assert max(used.values(),default=0)<=1
    # Independent enumeration of the retained endpoint sets and final edges.
    U=defaultdict(set)
    T=defaultdict(set)
    for v,w in pairs(live):
        if W[ell(v,w)]>=h and cost[w]>=cost[v]:
            U[v].add(w)
        if W[ell(v,w)]>=t:
            T[v].add(w)
    for v in U:
        assert sum(len(set(adj[w]) & T[v]) for w in U[v])==deltas[v]
    # Projection condition and discrete Loomis-Whitney, including sparse cores.
    def keep(v):
        side,q=v
        return all((side,q[:i]+q[i+1:]) in live for i in range(4))
    V4={v for v in triples_or_quads(4) if keep(v)}
    after=sum(v in V4 and w in V4 for v,w,c in E4)
    assert len(E4)-after<=4*H*lost
    by_map=Counter()
    for v,w in pairs(V4):
        if v[0]==0 and w[0]==1:
            by_map[ell(v,w)]+=1
    assert all(n**3<=W[L]**4 for L,n in by_map.items())
    totals.update(cases=1, E3=len(E), E4=len(E4), removed3=lost, kept4=after,
                  pairs4=sum(by_map.values()), oriented=oriented,
                  low_extensions=sum(low_by.values()),high_extensions=sum(deltas.values()))


def main():
    if not __debug__:
        raise RuntimeError("Please run with assertions enabled.")
    powers()
    factorial_intervals()
    rand=Random(478)
    totals=Counter()
    for p in (5,7,11,13,17,23,29,37):
        for trial in range(9):
            n=min(p,5+(trial%3))
            if trial==0:
                X=Y=set(range(n))
            else:
                X=set(rand.sample(range(p),n))
                Y=set(rand.sample(range(p),n))
            pools={c:[x for x in sorted(X) if (c+c*c*x)%p in Y] for c in range(1,p)}
            H=max(4,min(n,sorted(map(len,pools.values()),reverse=True)[min(2,p-2)]))
            dom={c:rand.sample(xs,H) for c,xs in pools.items() if len(xs)>=H}
            if not dom:
                continue
            if len(dom)>n:
                dom={c:dom[c] for c in rand.sample(sorted(dom),n)}
            check_graph(p,X,Y,dom,trial%3,totals)
    assert all(totals[k]>0 for k in ('E3','E4','removed3','kept4','pairs4','oriented',
                                     'low_extensions','high_extensions'))
    for key,value in totals.items():
        print(key, value)
    print('All checks passed.')


if __name__=='__main__':
    main()
