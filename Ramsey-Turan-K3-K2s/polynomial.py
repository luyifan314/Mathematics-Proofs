"""Appendix A. For q=4,5 count permitted red graphs and verify the degree.
Python >=3.10. The direct inclusion-exclusion and the branch count are independent
ways to evaluate N_r(F). Only forest generation is imported from formula.py.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb, lcm
from fractions import Fraction as Q
import argparse
from formula import parts, forests, flatten, ram


def clauses(E, B):
    n = len(E)
    W = [(u, v) for u, v in combinations(range(n), 2) if set(E[u]).isdisjoint(E[v])]
    ix = {e:1<<i for i,e in enumerate(W)}
    T = set()
    A = set()
    for t in combinations(range(n), 3):
        z = sum(ix.get(e,0) for e in combinations(t, 2))
        if z.bit_count() == 3:
            T.add(z)
    # A matching of B+1-size among these edges is an exact witness.
    for size in range(B//2+1, min(B,n)+1):
        for s in combinations(range(n),size):
            d = B+1-size
            if any(len({v for i in j for v in E[i]}) == 2*d for j in combinations(s,d)):
                z = sum(ix.get(e,0) for e in combinations(s,2))
                if not z:
                    return len(W), (), (0,)
                A.add(z)
    # If C contains a mandatory subclause, C is redundant.
    A = [a for a in A if not any(a!=b and (a&b)==b for b in A)]
    return len(W), tuple(sorted(T)), tuple(sorted(A))


def signed_unions(family):
    values = Counter({0:1})
    for c in family:
        for mask,w in list(values.items()):
            values[mask|c] -= w
        values = Counter({m:v for m,v in values.items() if v})
    return values


def inclusion_exclusion(w,T,A):
    plus = signed_unions(T)
    minus = signed_unions(A)
    return sum((x*y) << (w-(i|j).bit_count()) for i,x in plus.items()
               for j,y in minus.items() if not i&j)


def split_count(w,T,A):
    # Count the same assignments by conditioning on one bit. A clause in T
    # requires at least one zero, and a clause in A at least one one.
    @lru_cache(None)
    def walk(k, t, a):
        if not (t or a):
            return 1<<k
        c=min(t+a,key=int.bit_count)
        if not c:
            return 0
        b=c&-c
        def keep(C):
            return tuple(x for x in C if not x&b)
        def shorten(C):
            return tuple(sorted(set(x&~b for x in C)))
        return walk(k-1,keep(t),shorten(a))+walk(k-1,shorten(t),keep(a))
    ans = walk(w,T,A)
    walk.cache_clear()
    return ans


def polynomial(q):
    D=lcm(*range(1,comb(q,2)+1))
    poly=Counter()
    calls=dual=0
    for r in (0,1):
        B=q-1-r
        m=ram(B)-1
        k=ram(B//2+1)-1
        for f,c in forests(list(parts(m,B,k)),m,k):
            w,t,a=clauses(flatten(f),B)
            calls+=1
            value=split_count(w,t,a)
            if len(t)+len(a)<=19:
                dual+=1
                if value!=inclusion_exclusion(w,t,a):
                    raise ArithmeticError((q,r,f))
            if value:
                z=(c+r)*D
                assert z.denominator==1
                poly[int(z)]+=value
    top=max(poly)
    print('q',q,'D',D,'forests',calls,'also checked by inclusion-exclusion',dual)
    print('exponent: coefficient',dict(sorted(poly.items())))
    print('degree',top,'density',(1-Q(D,top))/2,flush=True)
    return (1-Q(D,top))/2


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('q',type=int,nargs='*',default=[4,5])
    for arg in p.parse_args().q:
        if arg<4:raise ValueError("q must be at least 4")
        result=polynomial(arg)
        expected={4:Q(1,3),5:Q(2,5),6:Q(5,12)}
        if arg in expected and result!=expected[arg]:
            raise ArithmeticError(result)
