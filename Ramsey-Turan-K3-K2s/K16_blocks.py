"""Construct the 32-point witness from two smaller graphs.
Verify its two-block proof, independently of enumerating 32-point sets.
"""
from collections import Counter
from K16 import R
X = [1188672,202832,1623168,2248192,1090306,235776,574467,2499076,
     2375729,589977,77900,1318954,1836066,527505,65868,2359412,2115106,
     171,39296,2110020,2103317,1671560]
Y = [322,37,266,212,40,210,553,808,133,192]
def bitlist(x):
    return [i for i in range(x.bit_length()) if x>>i&1]
def make():
    g=X+[y<<22 for y in Y]
    for i in range(21):
        j=min(i//4,4)
        for k in (22+j,27+j):
            g[i]|=1<<k
            g[k]|=1<<i
    for i,k in ((18,22),(17,24)):
        g[i]|=1<<k
        g[k]|=1<<i
    return g
def independent(g,u):
    if not u:
        yield 0
        return
    b=u & -u
    yield from independent(g,u-b)
    for z in independent(g,(u-b)&~g[b.bit_length()-1]):
        yield b|z
def blockcheck():
    g=make()
    assert g==R and all(0<=v<2**32 and not (v>>i&1) for i,v in enumerate(g))
    for i,v in enumerate(g):
        for j in bitlist(v):
            assert g[j]>>i&1 and not (g[j]&v)
    M=(1<<22)-1
    C=Counter()
    for y in independent(g,1023<<22):
        u=M
        for j in bitlist(y):u&=~g[j]
        a=max(x.bit_count() for x in independent(g,u))
        h=((y>>22|y>>27)&31).bit_count()
        assert a+h==7 and y.bit_count()-h<=1
        C[h,y.bit_count()-h]+=1
    print(sorted(C.items()))
if __name__=='__main__':blockcheck()
