"""Standalone exact exterior algebra and Lorentz-Clifford checks.
Only Python 3.10+ standard library. No data files. Run without -O.
Indices 0,1,...,10 and the signature are local to each test.
"""
from collections import Counter
from itertools import combinations
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run the checks without -O.")


def sign(a,b):
    return (-1)**sum(j>k for j in a for k in b)


def add(*xs):
    d={}
    for x in xs:
        for k,v in x.items():
            d[k]=d.get(k,0)+v
    return {k:v for k,v in d.items() if v}


def mul(s,x):
    return {k:s*v for k,v in x.items() if s*v}


def wedge(*xs):
    t={():1}
    for x in xs:
        t=add(*({tuple(sorted(a+b)):sign(a,b)*s*v}
                for a,s in t.items() for b,v in x.items() if set(a).isdisjoint(b)))
    return t


def e(*idx):
    return wedge(*({(i,):1} for i in idx))


def ins(x,A):
    t={}
    for k,v in A.items():
        for j,i in enumerate(k):
            if x.get(i,0):
                a=k[:j]+k[j+1:]
                t[a]=t.get(a,0)+v*x[i]*(-1)**j
    return add(t)


def pull(A,cols):
    # Each column contains the old coordinates of a new basis vector.
    rows={}
    for j,col in cols.items():
        for i,v in col.items():
            if v:rows.setdefault(i,{})[(j,)]=v
    return add(*(mul(c,wedge(*(rows.get(i,{}) for i in k))) for k,c in A.items()))


def inner(A,B):
    return sum(x*B.get(k,0) for k,x in A.items())


def lower(x):
    return {(i,):v for i,v in x.items() if v}


def norm(x):
    return sum(a*a for a in x.values())


def R(x,B):
    return add(wedge(lower(x),ins(x,B)),mul(-F(norm(x),2),B))


def decomposition(G):
    # v_0=k, v_10=n with k.n=1, K=e^10, N=e^0.
    cols={i:{i:1} for i in range(1,10)}
    return (pull(ins({0:1},ins({10:1},G)),cols),
            pull(ins({10:1},G),cols),
            pull(ins({0:1},G),cols),pull(G,cols))


def charts():
    # General skew 4-tensor, including all 330 basis coefficients.
    G={p:1+((97*j+31)%37) for j,p in enumerate(combinations(range(11),4))}
    A,B,C,D=decomposition(G)
    assert G==add(wedge(e(10,0),A),wedge(e(10),B),wedge(e(0),C),D)
    for x in ({1:2,6:-1,7:3,9:1},{1:1},{i:F(i-5,3) for i in range(1,10)}):
        k={0:1,10:-F(norm(x),2),**x}
        screens={i:{i:1,10:-x.get(i,0)} for i in range(1,10)}
        assert pull(ins(k,G),screens)==add(C,ins(x,D),wedge(lower(x),A),R(x,B))
        n={10:1,0:-F(norm(x),2),**x}
        move={i:{i:1,0:-x.get(i,0)} for i in range(1,10)}
        AA,BB,CC,DD=decomposition(pull(G,{0:{0:1},10:n,**move}))
        assert CC==C
        assert AA==add(A,mul(-1,ins(x,C)))
        assert DD==add(D,mul(-1,wedge(lower(x),C)))
    print("screen chart (40) and null partner change, general 330-term tensor")


def kraines():
    # Euclidean plane 0..7.
    w=[add(e(4,5),e(7,6)),add(e(6,4),e(7,5)),add(e(7,4),e(5,6))]
    cyc=[(1,2,3),(2,3,1),(3,1,2)]
    forms=[add(e(0,i),e(k,j),w[i-1]) for i,j,k in cyc]
    G=mul(F(1,2),add(*(wedge(z,z) for z in forms)))
    C=ins({0:1},G)
    assert C=={(1,2,3):-3,(1,4,5):1,(1,6,7):-1,(2,4,6):-1,
               (2,5,7):-1,(3,4,7):-1,(3,5,6):1}
    a={tuple(range(8)):30}
    assert wedge(G,G)==a
    act=lambda w,x:{i:v for (i,),v in ins(x,w).items()}
    for i in range(8):
        p={i:1}
        for h,j,k in cyc:
            om=forms[h-1]
            assert act(om,act(om,p))=={i:-1}
            assert act(om,act(forms[j-1],p))=={a:-v for a,v in act(forms[k-1],p).items()}
        for j in range(8):
            assert inner(ins(p,G),ins({j:1},G))==15*int(i==j)
    print("quaternionic identities, contraction norm 15, G wedge G coefficient 30")
    for C3,unit,d in ((C,{0:1},15),(ins({3:1,5:2},G),{3:1,5:2},75)):
        assert inner(C3,C3)==d
        M=[[inner(ins({i:1},C3),ins({j:1},C3)) for j in range(8)] for i in range(8)]
        for i,j in ((i,j) for i in range(8) for j in range(8)):
            h=norm(unit)
            assert sum(M[i][l]*M[l][j] for l in range(8))==(
                14*h*M[i][j]-33*h*(h*(i==j)-unit.get(i,0)*unit.get(j,0)))
    D=add(G,mul(-1,wedge(e(0),C)))
    # Build spacetime chart of (47). b=1/2 gives unit positive N+bK.
    b=F(1,2)
    Gspace=add(wedge(add(e(0),mul(b,e(10))),C),D)
    x,y={1:1,2:1,4:1},{8:1}
    c=1-b*F(norm(y),2)
    for t in (1,2,F(-1,3)):
        z={**y,**{i:t*c*r for i,r in x.items()}}
        k={0:1,10:-F(norm(z),2),**z}
        cols={i:{i:1,10:-z.get(i,0)} for i in range(1,10)}
        actual=mul(1/c,pull(ins(k,Gspace),cols))
        old=add(C,mul(t,ins(x,D)),mul(b*c*t*t,R(x,C)))
        new=add(old,mul(t*b,wedge(lower(y),ins(x,C))))
        assert actual==new and old!=new
    print("direct spacetime restriction confirms (50), omitted mixed term fails 3 tests")


# Lorentzian signature -+...+, e_i now the Clifford elements of frame vectors.
# An ordered product represents the Clifford image of the wedge of their flats.
def cp(a,b):
    return tuple(sorted(set(a)^set(b))),sign(a,b)*(-1 if 0 in a and 0 in b else 1)


def majorana():
    # Store a signed one-blade term as indices,coefficient.
    def product(*xs):
        u=()
        c=1
        for v,d in xs:
            u,s=cp(u,v)
            c*=d*s
        return u,c
    def adj(x):
        m=len(x[0])
        return x[0],x[1]*(-1)**(m*(m+1)//2)
    def terms(*a):
        return add(*({p:v} for p,v in a))
    def axis(i):
        return ((i,),1)
    def om(i,g):
        # 24 times Omega_i, using 3G e_i - e_i G
        left=product((g,3),axis(i))
        right=product(axis(i),(g,-1))
        return next(iter(terms(left,right).items()))
    counts=Counter()
    pairs=0
    for g in combinations(range(11),4):
        os=[om(i,g) for i in range(11)]
        for x,y in combinations(range(11),2):
            z=terms(product(adj(os[x]),axis(y)),product(axis(y),os[x]),
                    product(adj(os[y]),axis(x)),product(axis(x),os[y]))
            assert z=={}
            if (x in g)!=(y in g):
                assert not terms(product(adj(os[x]),axis(y)),product(axis(y),os[x]))
            c=terms(product(os[x],os[y]),product(os[y],os[x],((),-1)))
            assert all(len(w)==2 for w in c)
            pairs+=1
        for x,y,z in combinations(range(11),3):
            left={}
            for a,b,d in [(x,y,z),(y,z,x),(z,x,y)]:
                v=product(axis(b),axis(d))
                left=add(left,terms(product(adj(os[a]),v),product(v,os[a])))
            s=len({x,y,z}&set(g))
            # The RHS is +24 times the Clifford image of i_z i_y i_x G.
            right=mul(24,ins({z:-1 if z==0 else 1},ins({y:-1 if y==0 else 1},
                        ins({x:-1 if x==0 else 1},{g:1}))))
            assert left==right,(g,x,y,z,left,right)
            counts[s]+=1
    print("Lorentz Killing current and bivector curvature, coordinate simple blades",pairs)
    print("Majorana differential identity (41), all 4-blades and 3-frame choices",sorted(counts.items()))


if __name__=="__main__":
    charts()
    kraines()
    majorana()

