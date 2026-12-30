"""Exact NW to NE wave-side controls. Python >=3.10, standard library.
Run without -O, with killing_clifford.py in this directory.
All operator products refer to Clifford volume +1 on the real sixteen.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from killing_clifford import C, word as g, gram, connection, nullity, sample, comm

if not __debug__:
    raise RuntimeError("Run the checks without -O.")
I = C(1)
E = [g(i) for i in range(1, 10)]
F26 = {(1,2,3):-3, (1,4,5):1, (1,6,7):-1, (2,4,6):-1,
       (2,5,7):-1, (3,4,7):-1, (3,5,6):1}


def tide(values, pairs=None):
    M = [[m*int(i==j) for j in range(9)] for i,m in enumerate(values)]
    for (a,b),m in (pairs or {}).items():
        M[a-1][b-1] = M[b-1][a-1] = m
    return M


def real_count(d, w):
    a = gram(d)
    b = nullity(a)
    chain = [b]
    # ker G_n comprises the conditions through order n.
    # G_{n+1}=G_0+W^t G_n W. Stop at 0 or invariant dimension.
    h = a
    for _ in range(15):
        if b==0:
            break
        h = a + w.star()*h*w
        c = nullity(h)
        chain.append(c)
        assert 0<=c<=b
        if b==c:
            break
        b=c
    return 16+b,chain


def inspect(label,M,f,F,count):
    assert sum(M[i][i] for i in range(9)) == 18*sum(v*v for v in F.values())
    d,w = connection(M,f,F)
    computed, chain = real_count(d,w)
    assert count==computed,(label,computed)
    print(label,"quotient nullities",chain,"local count",computed)
    return gram(d),w


def rotation24(t,b,sign=1):
    M=tide([t*t]*2+[4*t*t]*3+[t*t+9*b*b]*4)
    f={(1,2):t*sign}
    F={(3,4,5):t,(1,6,7):b,(1,8,9):b}
    return M,f,F


def examples():
    inspect("flat",tide([0]*9),{},{},32)
    inspect("single volume",tide([4]*3+[1]*6),{},{(1,2,3):1},32)
    M=tide([36]*7+[9]*2)
    a,T=inspect("Michelson (42)",M,{},F26,26)
    p=(25+T*T)*Q(1,16)
    assert p==p.star() and p*p==p and p.trace()==10
    assert a==55296*(1-p)
    assert T*p == -3*g(8,9)*p and T*(1-p)==5*g(8,9)*(1-p)
    bad=F26.copy()
    bad[(1,2,3)]=3
    z,w=connection(M,{},bad)
    assert gram(z)*p
    print("same trace, flipped large coefficient",real_count(z,w))
    z,w=connection(tide([36]*6+[35,10,9]),{},F26)
    assert nullity(gram(z))==0
    inspect("rotating 17",*sample(),17)
    F={(1,2,3):1,(1,2,5):1,(4,7,8):1}
    f={(3,9):1,(4,9):1,(6,9):1}
    M=tide([9,9,6,6,6,3,6,6,3],{(1,8):3,(2,7):-3,(3,4):-3,(3,5):3,(4,5):-3})
    a,w=inspect("time-dependent kernel control",M,f,F,18)
    assert nullity(a)==4 and nullity(a+w.star()*a*w)==2
    F={(1,2,5):1,(1,3,8):-1,(1,4,7):1,(2,3,7):-1,(2,4,8):-1,
       (3,4,5):2,(3,5,8):-1,(3,6,7):-1}
    M=tide([36,36,9,9,45,18,18,18,9],{(1,5):-18,(2,6):-18,(3,7):-9,(4,8):9})
    a,w=inspect("rotating 19",M,{(6,9):3},F,19)
    assert nullity(a)==3 and nullity(a+w.star()*w)==3
    inspect("rotating 24",*rotation24(2,2),24)
    inspect("opposite rotation with same initial F,M",*rotation24(2,2,-1),16)
    theta=g(6,7,8,9)
    assert theta.star()==theta and theta*theta==I and theta.trace()==0
    # Degree <=4 in each variable. Five interpolation nodes in each suffice
    # for a polynomial identity. These checks include b=0 and t=0.
    for t,b in product(range(-2,3),repeat=2):
        d,w=connection(*rotation24(t,b))
        assert gram(d)==576*(t*t*b*b+2*b**4)*(1-theta)
        assert w*(1+theta)==C()
    print("rotating 24 Gram and marked transport, 5 by 5 exact interpolation")


def corrections():
    wrong=Counter()
    for abc in combinations(range(1,10),3):
        T=g(*abc)
        X=E[0]
        K=[(T+3*a*T*a).divide(2) for a in E[:2]]
        d=len(set(abc)&{1,2})
        T0,T1,T2=[int(d==m)*T for m in range(3)]
        assert K[0]+K[1]==-2*T0+T1+4*T2
        assert K[0]-K[1]==3*X*T1*X
        assert (K[0]+K[1]!=-2*T0+4*T2)==(d==1)
        assert X*T2==T2*X and X*T0==-T0*X
        J=g(1,2)
        assert J*T1==-T1*J
        assert (3*X*K[0]*X-K[0])==4*T
        wrong[d]+=1
    assert wrong==Counter({0:35,1:42,2:7})
    print("corrected (33) all 84 triples, old mean fails on",wrong[1])
    # Coefficient 1,2,3,4 after transpose in (24), and all Clifford grades.
    for degree,l in enumerate([9,-7,-5,3,1]):
        for a in combinations(range(1,10),degree):
            z=g(*a)
            assert sum(e*z*e for e in E).star()==l*z
    print("compression form (24) on the 256-blade basis")
    # Full T^2 polarization for trace and skew identities on pairs.
    triples=[g(*a) for a in combinations(range(1,10),3)]
    bs=[[(e*t+3*t*e).divide(2) for e in E] for t in triples]
    k=0
    for i,T in enumerate(triples):
        for j in range(i+1):
            D=triples[j]
            # (13) for general T, polarized at two basis blades.
            cross=sum(b.star()*d for b,d in zip(bs[i],bs[j]))
            assert cross+cross.star()==36*int(i==j)*I
            H=T*D+D*T
            assert all(a.bit_count() in (0,4) for a in H)
            k+=1
    assert k==84*85//2
    print("all quadratic coefficients of the charge norm (13)",k)
    for T in triples:
        for e in E:
            r=2*e*T+6*T*e
            assert r-r.star()==8*(T*e+e*T)
    for a in combinations(range(1,10),4):
        H=g(*a)
        for e in E:
            r=9*H*e+e*H
            assert r-r.star()==8*comm(H,e)
    print("skew compression (23) on all triple derivatives and grade-four squares")


def signs():
    s=list(product([-1,1],repeat=4))
    xy=[(a+b+2*c,a-b+2*d) for a,b,c,d in s]
    assert (0,0) not in xy
    slopes=Counter(Q(x,y) if y else "inf" for x,y in xy)
    assert slopes==Counter({0:4,"inf":4,2:2,-2:2,Q(1,2):2,Q(-1,2):2})
    nil=sum(x in (0,2) for x,y in xy)
    assert nil==8
    print("case (b) projective ratios",slopes,"pure nilpotent kernel",nil)
    c=[i+j+k for i,j,k,l in s]
    assert Counter(c)==Counter({3:2,1:6,-1:6,-3:2})
    d=Counter((i,j+k) for i,j,k,l in s)
    assert d==Counter({(i,j):2*(1+(j==0)) for i in [-1,1] for j in [-2,0,2]})
    print("case (c)",Counter(c),"case (d)",d)
    spectra=lambda k:[(s,u,v) for s in range(10) for u in range(0,k+1,2)
                        for v in range(0,k+1-u,2) if 3*s==9+2*u-v]
    assert spectra(5)==[(3,0,0)]
    assert spectra(6)==[(1,0,6),(3,0,0),(3,2,4),(5,4,2),(7,6,0)]
    print("Einstein spectrum enumeration",spectra(5),spectra(6))
    # An exact weight multiplicity check for arbitrary positive coefficients.
    # A common weight below half defines an intersecting condition on sign rows.
    # Only subset-family combinatorics, no discretization of the coefficients.
    for m in range(1,5):
        sets=[frozenset(t) for k in range(m+1) for t in combinations(range(m),k)]
        need=(5+2**(4-m)-1)//2**(4-m)
        ok=[]
        for A in combinations(sets,need):
            if any(x<=y or y<=x or len(x|y)==m for x,y in combinations(A,2)):
                continue
            # No subset of full weight is below half.
            if any(len(x)==m for x in A):continue
            ok.append(A)
        if m==1:assert ok==[(frozenset(),)]
        if m==3:assert len(ok)==1 and all(len(z)==1 for z in ok[0])
        if m in (2,4):assert not ok
        print("weight subset test",m,"planes, required",need,"permitted",len(ok))


if __name__=="__main__":
    examples()
    corrections()
    signs()

