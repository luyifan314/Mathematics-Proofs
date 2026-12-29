"""A 32-vertex counterexample for K3 vs K16. Standalone Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
R = [139600704,138614864,140035200,140660224,277914370,277059840,277398531,
     279323140,556023857,554238105,553726028,554967082,1109132322,1107823761,
     1107362124,1109655668,2216707618,2231369899,2218826112,2216702532,2216695829,
     1671560,1350828047,155189488,1115819776,889253888,169803776,880803855,
     2319450352,3389001472,557903872,807337984]
P = [(i,i+5) for i in range(22,27)]
def verify():
    assert len(R)==32
    for i,row in enumerate(R):
        assert 0<=row<2**32 and not (row>>i & 1)
        for j,col in enumerate(R):
            assert row>>j&1==col>>i&1
            if row>>j&1: assert not (row & col)
    assert all(not (R[i]>>j&1) for i,j in P)
    I=[0]
    for i,row in enumerate(R):
        I.extend([x|1<<i for x in I if not row & x])
    B=Counter(2*x.bit_count()-sum((x>>i & x>>j)&1 for i,j in P) for x in I)
    assert max(B)==15
    w=[3]*22+[2]*10
    d=Q(sum((1 if (i,j) in P else 2)*w[i]*w[j] for i,j in combinations(range(32),2)),2*sum(w)**2)
    assert d==Q(83,172) and d>Q(41,85)
    print(len(I),'red-independent sets')
    print('Independent sets by cardinality',sorted(Counter(x.bit_count() for x in I).items()))
    print('Blue costs',sorted(B.items()))
    print('Effective order',1/(1-2*d),'density',d,'gap over 27/56',d-Q(27,56),'gap over 41/85',d-Q(41,85))
if __name__=='__main__': verify()
