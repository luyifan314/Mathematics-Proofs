"""Finite checks for the two cyclic examples in the fixed-ratio preprint.
Run python3 -B fixed_types.py, without -O. No external data are used.
This checks the graph of types and the coefficients, not the asymptotic
probability estimates or the Hu--Lin stability input.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm


def independent(G):
    I = [0]
    for v, nb in enumerate(G):
        I += [S | (1 << v) for S in I if not S & nb]
    return I


def independent_search(G, need, V):
    if need == 0:
        return True
    while V.bit_count() >= need:
        bit = V & -V
        V ^= bit
        if independent_search(G, need - 1, V & ~G[bit.bit_length() - 1]):
            return True
    return False


def test(s, r, dist, b, blocks, target, threshold):
    a = s - 1
    H = [sum(1 << j for j in range(r) if min((j-i)%r, (i-j)%r) in dist)
         for i in range(r)]
    m = sum(row.bit_count() for row in H)//2
    assert all(not (H[i] & H[j]) for i, j in combinations(range(r), 2)
               if (H[i] >> j) & 1)
    I = independent(H)
    assert max(S.bit_count() for S in I) == a
    assert sorted(sum(blocks, [])) == list(range(r))
    assert all((H[i] >> j) & 1 for B in blocks for i, j in combinations(B, 2))
    u, x = 1 - (a+1)*b, (1-b)/a
    d = r*x-u
    R = 2*max(Q(4), len(blocks)+u+r*b)
    T = R+d
    assert T >= 6 and 1/((r+1)*T) == threshold
    assert d/2+m*x*x+r*b*x == target
    k = lcm(b.denominator, u.denominator, (R/2).denominator)
    N = int(k*R/2)
    W = [b]*r+[u]
    # Left types. Label r denotes U; -1 denotes an unmarked type.
    label = []
    for B in [[r]+blocks[0]]+blocks[1:]:
        for i in B:
            label.extend([i]*int(k*W[i]))
        label.extend([-1]*k)
    assert len(label) <= N
    label.extend([-1]*(N-len(label)))
    left = [sum(1 << ((z+j)%N) for j in range(k)) for z in range(N)]
    assert all(row.bit_count() == k for row in left)
    assert all(sum((row >> z) & 1 for row in left) == k for z in range(N))
    # The allowed graph across the two sides is complete bipartite.
    # On the right all types are unmarked and translation is transitive.
    right = [sum(1 << j for j in range(N) if not left[i] & left[j])
             for i in range(N)]
    assert not independent_search(right, k+1, (1 << N)-1)
    for S in I:
        P = [sum(1 << j for j in range(r) if i != j and not ((H[i] >> j) & 1)
                 and not ((S >> i) & (S >> j) & 1)) for i in range(r)]+[0]
        assert max(sum(w for i,w in enumerate(W) if A >> i & 1)
                   for A in independent(P)) <= 1
        allowed = [0]*N
        for i,j in combinations(range(N),2):
            if left[i] & left[j]:
                continue
            v,w = label[i],label[j]
            if min(v,w) >= 0 and not ((P[v] >> w) & 1):
                continue
            allowed[i] |= 1 << j
            allowed[j] |= 1 << i
        assert not independent_search(allowed,k+1,(1 << N)-1)
    print(f"K{2*s}: r={r}, m={m}, k={k}, N={N}, deletion patterns={len(I)}, "
          f"coefficient={target}, lower-bound interval ends at {threshold}")


if __name__=='__main__':
    test(3,5,{2},Q(1,10),[[0],[1,3],[2,4]],Q(161,80),Q(10,597))
    test(5,13,{1,5},Q(1,5),[[i,i+1] for i in range(0,12,2)]+[[12]],
         Q(143,50),Q(5,1526))

