"""Open-neighbourhood construction. All masks use zero-based labels.
No files, packages, network or precomputed Ramsey tables are needed to check
the graphs. The comparison density uses the known numbers R(3,s).
The 27-vertex graph extends r37_22.g6, row 18 in B. McKay's Ramsey data.
"""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter

def add(R,i,j):
    assert 0 <= i < len(R) and 0 <= j < len(R) and i != j
    R[i] |= 1<<j
    R[j] |= 1<<i

def inspect(R):
    n = len(R)
    sets = [0]
    for i,v in enumerate(R):
        assert 0 <= v < 1<<n and not v>>i&1
        for j in range(n):
            assert (v>>j&1)==(R[j]>>i&1)
            if v>>j&1:
                assert not v&R[j]
        sets.extend([x|1<<i for x in sets if not x&v])
    return sets

def split(H,A):
    # Each component of H[A] is a singleton or an edge. A component has
    # number f and a local bit i. Across f<g, a vertex with local bit i
    # and one with bit j get one red edge between copies j and i xor 1.
    assert len(A)==len(set(A))
    assert all(not H[i]&H[j] for i,j in combinations(A,2))
    n=len(H)
    copies=[[i] for i in range(n)]
    groups=[]
    for j,v in enumerate(A):
        copies[v].append(n+j)
        a=[w for w in A if H[v]>>w&1]
        assert len(a)<=1
        if not a or v<a[0]:groups.append([v]+a)
    R=[0]*(n+len(A))
    for u,v in combinations(range(n),2):
        if H[u]>>v&1:
            for i in copies[u]:
                for j in copies[v]:
                    add(R,i,j)
    for F,G in combinations(groups,2):
        for i,v in enumerate(F):
            for j,w in enumerate(G):
                add(R,copies[v][j],copies[w][i^1])
    return R,[sum(1<<j for j in copies[i]) for i in A]

def four():
    H=[0]*8
    for i in range(4):
        add(H,i,(i+1)%4)
        add(H,i,i+4)
        add(H,i+4,4+(i+2)%4)
    return H,[4,5,6,7]

def six():
    # Article, page 5. The graph before duplicating vertices b_i.
    a,u,v,b=[0,1,3,2],[7,4,8,11],[12,13,15,14],[10,9,5,6]
    H=[0]*17
    for i in range(4):
        f,g,h=i^1,3-i,(i+2)%4
        add(H,16,a[i])
        for z in (a[i],u[i],v[i],b[f]):add(H,b[i],z)
        for z in (u[f],u[h],a[g],v[g]):add(H,u[i],z)
        add(H,v[i],v[h])
        for d in (1,2):add(H,a[i],v[(i+d)%4])
    return H,b

def seven():
    return [
        362048,85008,600448,1119008,295586,534616,147873,1053780,
        296012,149529,532867,1053222,428168,1197092,795202,1577233,
        15,2110016,2117905,2147364,2140296,1966080
    ],[21,17,16,1]

def eight():
    return [
        3245056,15229056,5281920,26609728,4997280,10625104,37818920,
        50332950,5964416,10536256,14977,36242444,9307204,18121762,
        18022930,664069,8669505,33607976,35729432,16816402,33579277,
        17041955,67109206,67179050,69755016,68552896,62914560
    ],[26,22,10,0]

def check(s,Ramsey,template):
    H,A=template()
    I=inspect(H)
    assert max(x.bit_count() for x in I)==s-1
    assert len(H)==Ramsey-1
    R,P=split(H,A)
    for p in P:
        assert p.bit_count()==2
        assert all(not (p>>i&1 and R[i]&p) for i in range(len(R)))
    J=inspect(R)
    counts=Counter(x.bit_count() for x in J)
    cost=max(2*x.bit_count()-sum(x&p==p for p in P) for x in J)
    assert cost<2*s
    # Also recalculate the density from the edge weights alone.
    w=[2 if any(p>>i&1 for p in P) else 3 for i in range(len(R))]
    edge=Q(sum(w[i]*w[j]*(1 if (1<<i|1<<j) in P else 2)
               for i,j in combinations(range(len(R)),2)),2*sum(w)**2)
    D=len(H)+Q(len(P),3)
    assert edge==(1-1/D)/2
    gap=edge-Q(Ramsey-1,2*Ramsey)
    assert gap>0
    print('q',2*s,'base',len(H),'groups',A,'order',len(R),'cost',cost,
          'D',D,'density',edge,'gap',gap)
    print('  independent sets by size',sorted(counts.items()))
    print('  red neighbourhoods',R,'half-edge masks',P)

if __name__=='__main__':
    for data in [(4,9,four),(6,18,six),(7,23,seven),(8,28,eight)]:
        check(*data)
