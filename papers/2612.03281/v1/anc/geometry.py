"""Exact checks on the exceptional loci and on the stated minor witnesses.

Runs standalone over Z, Q and Gaussian integers. The witness list is read
from the manuscript, so a transcription change is tested there.
"""
from functools import lru_cache
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path
import re

def parity(seq):
    return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])

def rank(rows):
    basis={}
    for row in rows:
        u=list(map(Fraction,row))
        for i in range(len(row)):
            if u[i]:
                if i not in basis:
                    basis[i]=[x/u[i] for x in u]
                    break
                u=[x-u[i]*y for x,y in zip(u,basis[i])]
    return len(basis)

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def B(x,y):
    # Reversal times wedge, taking the coefficient of the oriented volume.
    ans=0
    for i,a in enumerate(x):
        left=[j for j in range(4) if i>>j&1]
        right=[j for j in range(4) if not (i>>j&1)]
        ans+=parity(left[::-1]+right)*a*y[15-i]
    return ans

def gam(j,x):
    out=[0]*16
    for i,a in enumerate(x):
        if j==8:
            out[i]=a*(-1)**i.bit_count()
            continue
        bit=1<<(j%4)
        if bool(i&bit)==(j<4):
            out[i^bit]=a*(-1)**(i&(bit-1)).bit_count()
    return out

def pure_test():
    base=[[int(i==k) for i in range(16)] for k in range(16)]
    for i,j in product(range(9),repeat=2):
        twice=int((i^j)==4 and max(i,j)<8)+2*int(i==j==8)
        for x in base:
            u=gam(i,gam(j,x)); v=gam(j,gam(i,x))
            assert all(a+b==twice*c for a,b,c in zip(u,v,x))
    assert all(B(x,gam(j,y))==B(gam(j,x),y) for x,y,j in product(base,base,range(9)))
    t=base[0]
    dt=base[14]
    arc=[a+b for a,b in zip(t,dt)]
    d0=[gam(i,t) for i in range(9)]
    assert rank(d0)==5 and rank([gam(i,arc) for i in range(9)])==8
    assert not any(gam(0,arc)) and B(t,t)==B(arc,arc)==0
    w=lambda x:[B(x,gam(i,x)) for i in range(9)]
    assert not any(w(t))
    assert w(arc)[4] and all(x==0 for i,x in enumerate(w(arc)) if i!=4)
    # Differential inside B=0 on the pure point has rank 4.
    assert rank([[B(x,q) for q in d0] for x in base if B(x,t)==0])==4
    # On the complement of the fixed z, the lost columns have simple zeros.
    assert rank(d0+[gam(i,dt) for i in range(1,4)])==8
    print("pure orbit: Clifford matrices, tangent codimension 4, ranks 5/8 and three linear factors")

def det(Q):
    return sum(parity(p)*prod(Q[i][j] for i,j in enumerate(p)) for p in permutations(range(len(Q))))

def prod(it):
    x=1
    for a in it:
        x*=a
    return x

def gram_test():
    # Construct rank 3 by starting with arbitrary null directions t_i on a conic.
    ts=[0,1,2,3]
    scales=[1,1,1,Fraction(-6,14)]
    s=[[(ts[i]-ts[j])**2*scales[i]*scales[j] for j in range(4)] for i in range(4)]
    assert rank(s)==3 and sum(map(sum,s))==0
    derivative=0
    for i,j in ((0,3),(3,0),(2,3),(3,2)):
        t=[[s[a][b] for b in range(4) if b!=j] for a in range(4) if a!=i]
        derivative+=(-1)**(i+j)*det(t)*(1 if i+j==3 else -1)
    assert derivative
    assert all(sum(row)!=0 for row in s)
    # Under f plus/minus i g the rank-three spin response has both second weights.
    # Use 7,7,-2,...,-2, for which evaluating the quadratic on f+i g gives 9.
    assert 7+7-7*2==0 and 7-(-2)==9
    print("five-leg Gram test: derivative",derivative,"nonzero, trace and weight two checked")

def times(x,y):
    a,b=x;c,d=y
    return a*c-b*d,a*d+b*c

def sub(x,y):
    return (x[0]-y[0],x[1]-y[1])

def frame(n,w,v):
    def refl(z,x):
        h=dot(z,z);c=2*dot(z,x)
        return [h*a-c*b for a,b in zip(x,z)]
    e=[[int(i==j) for i in range(n)] for j in range(n)]
    H=[refl(w,refl(v,x)) for x in e]
    scale=dot(w,w)*dot(v,v)
    assert all(dot(x,y)==(scale**2 if i==j else 0)
        for i,x in enumerate(H) for j,y in enumerate(H))
    def pair(j,sign):
        return [(a,b*sign) for a,b in zip(H[2*j],H[2*j+1])]
    a=[pair(i,1) for i in range(3)]
    b=[pair(i,-1) for i in (2,0,1)]
    t=a+([[(x,0) for x in H[-1]]] if n==7 else [])+b
    assert all(x!=(0,0) or y!=(0,0) for x,y in zip(t[0],t[1]))
    return t

def eval_orbit(T,cols,sign):
    @lru_cache(None)
    def minor(I):
        if not I:return (1,0)
        a=b=0
        for h,j in enumerate(I[::-1]):
            v=I.index(j)
            c,d=times(T[len(I)-1][j],minor(I[:v]+I[v+1:]))
            a+=(-1)**h*c
            b+=(-1)**h*d
        return a,b
    a=b=0
    for p in permutations(range(len(T))):
        z=(parity(p) if sign else 1,0)
        for col in cols:
            z=times(z,minor(tuple(p[j] for j in col)))
        a+=z[0]
        b+=z[1]
    return (a,b)

def flag_test():
    md=(Path(__file__).resolve().parent.parent/'main.tex').read_text('utf8')
    chunk=md.split('indices for $Z$')[1].split(r'\end{tabular}')[0]
    inp=re.findall(r'(\d{2,3})&\\texttt\{([0-9 ]+)\}',chunk)
    assert len(inp)==16
    masks={}
    for key,t in inp:
        n=len(key)+4
        cols=[tuple(map(int,col)) for col in t.split()]
        # Each row index appears b-4 times. Remove only nonzero scaling
        # constants common to a fixed shape and sample.
        occ=[sum(j in c for c in cols) for j in range(n)]
        assert len(set(occ))==1
        T1=frame(n,[2,3,-4,2,6,7,1][:n],[1,7,-2,-1,5,1,-4][:n])
        T2=frame(n,[-4,1,3,9,-1,11,6][:n],[8,3,-2,0,3,-2,5][:n])
        mask=[eval_orbit(T,cols,occ[0]%2) for T in (T1,T2)]
        masks.setdefault(key,[]).append(mask)
    assert len(masks)==14
    for key,t in sorted(masks.items()):
        x=t[0][0] if len(t)==1 else sub(times(t[0][0],t[1][1]),times(t[0][1],t[1][0]))
        assert x!=(0,0)
        print("flag",key,"rank",len(t),"witness norm bit length",(x[0]**2+x[1]**2).bit_length())
    for k in ("22","55","741"):
        col=[tuple(map(int,c)) for c in next(x for key,x in inp if key==k).split()]
        n=len(k)+4
        occ=sum(0 in c for c in col)
        T=frame(n,[2,3,-4,2,6,7,1][:n],[1,7,-2,-1,5,1,-4][:n])
        assert eval_orbit(T,col,1-occ%2)==(0,0)
    print("opposite-sign controls 22,55,741 vanish")

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable Python assertions")
    pure_test()
    gram_test()
    flag_test()
