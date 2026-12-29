#!/usr/bin/env python3
"""Evaluate the tree / odd-cycle formula for D_q, with rational arithmetic.
Small instances only. See README.md for the proof of the pruning rules.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import argparse


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask -= bit


def ram(t):
    # Elementary upper bound for R(3,t).
    r = 3
    for j in range(3, t+1):
        r += j
        if j % 2 == 0 and r % 2 == 0:
            r -= 1
    return r


def key(tree):
    """A tree is a tuple of adjacency masks. Root at every possible vertex."""
    def encode(u, parent):
        return tuple(sorted(encode(v,u) for v in indices(tree[u]) if v != parent))
    return min(encode(u,-1) for u in range(len(tree)))


def trees(max_edges, degree_bound):
    level = [ (0,) ]
    for n in range(1, max_edges+1):
        new = {}
        for tree in level:
            for i, neighbours in enumerate(tree):
                if neighbours.bit_count() < degree_bound:
                    h = tree[:i] + (neighbours | (1 << n),) + tree[i+1:] + (1 << i,)
                    new[key(h)] = h
        level = list(new.values())
        yield from level


def tree_data(t):
    """Return (edges, maximum matching, capacity) if all cut tests pass."""
    counts = {}
    def dfs(u, parent, side):
        a,b = 1-side, side
        for v in indices(t[u]):
            if v != parent:
                x,z = dfs(v,u,1-side)
                a,b = a+x,b+z
        if parent >= 0:
            counts[u,parent] = (a,b,side)
        return a,b
    p,q = dfs(0,-1,0)
    for a,b,side in counts.values():
        if side == 1:          # Take the side of this cut containing the left endpoint
            a,b = p-a,q-b
        if q*a <= p*b:
            return None
    return tuple(counts), min(p,q), Q(2*p*q,p+q)


def parts(M, B, K):
    for t in trees(M,B-1):
        e = tree_data(t)
        if e is not None and e[1] <= K:
            yield e
    # A triangle and a three-leaf star have identical line graphs and scores.
    for n in range(5, M+1, 2):
        if n//2 <= K:
            yield tuple((i,(i+1)%n) for i in range(n)), n//2, Q(n,2)


def forests(pool, M, K, lo=0):
    """Multisets with bounded total edge count and matching number."""
    for j in range(lo,len(pool)):
        edges,k,c = pool[j]
        if len(edges)>M or k>K:
            continue
        yield (edges,),c
        for tail,score in forests(pool,M-len(edges),K-k,j):
            yield (edges,)+tail,score+c


def flatten(forest):
    lifted = []
    offset = 0
    for comp in forest:
        lifted.extend((offset+u,offset+v) for u,v in comp)
        offset += 1+max(max(e) for e in comp)
    return tuple(lifted)


def red_graph(E,B):
    """Find red edges meeting all over-budget sets and avoiding triangles."""
    n = len(E)
    conflict = [sum(1<<j for j,f in enumerate(E) if set(e) & set(f))
                for e in E]  # closed line neighbourhoods
    pairs = [(i,j) for i,j in combinations(range(n),2) if not conflict[i]>>j & 1]

    @lru_cache(None)
    def matching(s):
        if s == 0:
            return 0
        i = (s & -s).bit_length()-1
        return max(matching(s ^ (1<<i)), 1+matching(s & ~conflict[i]))

    clauses = set()
    for t in range(B//2+1, min(B,n)+1):
        for idx in combinations(range(n),t):
            s = sum(1<<i for i in idx)
            if t+matching(s) <= B:
                continue
            mask = sum(1<<j for j,(a,b) in enumerate(pairs) if s>>a&1 and s>>b&1)
            if not mask:
                return None
            clauses.add(mask)
    # A hit of c automatically hits every clause containing c.
    required = []
    for c in sorted(clauses,key=lambda z:(z.bit_count(),z)):
        if not any(c & a == a for a in required):
            required.append(c)

    def cover(todo, chosen, nbr):
        if not todo:
            return tuple(pairs[j] for j in indices(chosen))
        c = min(todo,key=int.bit_count)
        for j in indices(c):
            a,b = pairs[j]
            nn = nbr.copy()
            nn[a] |= 1<<b
            nn[b] |= 1<<a
            forbidden = sum(1<<l for l,(x,y) in enumerate(pairs) if nn[x] & nn[y])
            rest = [d & ~forbidden for d in todo if not d>>j & 1]
            if 0 not in rest:
                witness = cover(rest,chosen | (1<<j),nn)
                if witness is not None:
                    return witness
        return None
    return cover(required,0,[0]*n)


def solve(q):
    if q < 4:
        raise ValueError("q >= 4 required")
    best = Q(0)
    for r in (1,0):
        B = q-1-r
        M = ram(B)-1
        # In the range n >= B + R(3,B-2), every vertex lies in a
        # red-independent (B-1)-set. Its line degree is at least B-2.
        if B >= 4 and r+Q(2*M,B) <= best:
            M = min(M,B+ram(B-2)-1)
        K = ram(B//2+1)-1
        pool = list(parts(M,B,K))
        count = tests = 0
        for forest,c in forests(pool,M,K):
            count += 1
            if r+c <= best:
                continue
            tests += 1
            E = flatten(forest)
            R = red_graph(E,B)
            if R is not None:
                best = r+c
                witness = r,E,R
        print(f"  r={r}  B={B}  M={M}  K={K}  components={len(pool)}  forests={count}  tested={tests}")
    r,E,R = witness
    print(f"  r={r}  E(F)={E}  E(G)={R}")
    print(f"q={q}  D={best}  rho={(1-1/best)/2}")
    return best


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('q', nargs='*', type=int, default=[4,5])
    for q in parser.parse_args().q:
        answer = solve(q)
        expected = {4:3,5:5,6:6}
        if q in expected and answer != expected[q]:
            raise RuntimeError("small-case regression failed")
