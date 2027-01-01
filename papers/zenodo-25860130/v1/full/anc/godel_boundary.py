"""GB1-4. Boundary tests in the two chiral exterior modules and on real spinors.
Run with Python 3.12 and NumPy. No access to any remote service needed.
"""
from itertools import combinations, product
from collections import Counter
import numpy as np
from godel import S, V, PAIRS, J, maxwell, dot, flip, prod
from real_godel import blade, g, matrices, rates, curvature, rank, equal
from real_godel import conjugate_pair, eye


def family(c):
    assert sum(c)==0
    return tuple(2*(c[i]+c[j]) for i,j in PAIRS)


def count(c):
    return 12+2*sum(c[i]+c[j]==0 for i,j in PAIRS)


def compare(c,f,order,sign):
    assert sorted(order)==list(range(5)) and prod(sign)==1
    d=tuple(sign[k]*c[i] for k,i in enumerate(order))
    a=dict(zip(PAIRS,f,strict=True))
    b=tuple(sign[i]*sign[j]*a[tuple(sorted((order[i],order[j])))] for i,j in PAIRS)
    assert b==family(d)
    return d


def ht(p,q,s):
    c=(p,p,p,p-q,s*q)
    f=(-4*s*p,0,2*s*q,2*p-2*q,0,2*s*q,2*p-2*q,4*s*p-2*s*q,2*p+2*q,2*p)
    d=compare(c,f,(0,1,2,3,4),(-1,-1,1,1,1) if s==1 else (1,1,-1,-1,1))
    assert d==(-s*p,-s*p,s*p,s*(p-q),s*q)
    return d


def field_and_spin():
    # Testing the quadratic field residual on the four basis vectors and
    # their six sums tests every monomial, assuming the GD7 formulas.
    e=[tuple(int(j==i)-int(j==4) for j in J) for i in range(4)]
    for c in e+[tuple(x+y for x,y in zip(u,v)) for u,v in combinations(e,2)]:
        maxwell(c,family(c))
    print("all ten field monomials of a trace-free rate vector")
    for s in [1,-1]:
        for p,q in [(1,0),(0,1),(2,5),(1,2),(2,-2)]:
            assert count(ht(p,q,s))>=16
    orig=(2,2,1,1,0)
    f=(0,-6,2,4,-2,6,4,0,2,2)
    assert compare(orig,f,(1,0,3,2,4),(1,-1,1,-1,1))==(2,-2,1,-1,0)
    print("Harmark and Takayanagi (2.84) both signs, (2.85) verified")
    counts=Counter()
    for base in product(range(-3,4),repeat=4):
        c=base+(-sum(base),)
        f=family(c)
        def w(s):
            return -6*dot(c,s)
        def b(s):
            return prod(s)*sum(a*s[i]*s[j] for a,(i,j) in zip(f,PAIRS,strict=True))
        occ={s for s in S if w(s)==b(s)}
        assert len(occ)==count(c)
        live={s: [flip(s,i) for i in J if -12*c[i]*s[i]-b(s)-3*b(flip(s,i))] for s in occ}
        assert all(t in occ and not live[t] for r in live.values() for t in r)
        counts[len(occ)]+=1
    print("integral sign controls",sorted(counts.items()))
    assert set(counts)=={12,14,16,18,20,32}


def exterior():
    # Complex occupation basis. The tables represent the real entries of
    # each annihilator or creator. Both act on the full exterior algebra.
    I=np.eye(32,dtype=np.int64)
    a=np.zeros((5,32,32),dtype=np.int64)
    for b in range(32):
        for i in J:
            m=1<<i
            if b&m:a[i,b^m,b]=(-1)**((b&(m-1)).bit_count())
    for i,j in product(J,repeat=2):
        equal(a[i]@a[j].T+a[j].T@a[i],I*(i==j))
        equal(a[i]@a[j]+a[j]@a[i])
    four=[b for b in range(32) if b.bit_count()==4]
    two=[b for b in range(32) if b.bit_count()==2]
    passive=[b for b in two if not b&3]
    mixed=[b for b in two if b&3 in (1,2)]
    A=[a[j]@a[i] for i,j in PAIRS]
    H=A[0]+A[PAIRS.index((2,3))]
    assert rank(A[0][np.ix_(two,four)])==3
    assert rank(H[np.ix_(two,four)])==5
    tab=np.column_stack([B[np.ix_(mixed,four)].ravel() for B in A])
    assert rank(tab)==9 and not tab[:,0].any()
    # The mixed unitary block is tested on all three passive pairs.
    tab=np.column_stack([(a[i].T@a[j])[np.ix_(mixed,passive)].ravel()
                         for i in [0,1] for j in [2,3,4]])
    assert rank(tab)==6
    for lam in [0,1,-2]:
        # L=span(34+lam*vacuum,35,45). Conjugation sends each monomial
        # to its complementary set up to phase. Use the actual Hodge sign.
        q=I[:,four+passive].copy()
        q[0,5]=lam
        active=A[0]-A[0].T
        assert abs((active@q)[3,5])==abs(lam)
        # Opposite sector is real conjugate via product of real gammas.
        # Sign on creators is irrelevant to their joint span.
        conj=np.linalg.multi_dot([r+r.T for r in a])
        oq=conj@q
        assert rank(oq)==8
        # The positive vacuum is exceptional throughout. The extra line 12
        # appears at zero inclination only.
        for b in [0,3]:
            trial=np.column_stack([oq]+[B[:,b] for B in [*a,*a.transpose(0,2,1)]])
            assert rank(trial)==8+int(lam!=0 and b==3)
    print("exterior blocks ranks 3,5. Mixed coefficients 9,6. Tilted lines tested")


def spin(c):
    f=family(c)
    F=sum(v*blade([2*i,2*i+1,2*j,2*j+1]) for v,(i,j) in zip(f,PAIRS,strict=True))
    # Non-coordinate rotation from a product of two reflections.
    K=5*eye(10)-np.ones((10,10),dtype=np.int64)
    K[:,0]*=-1
    L=sum(g)@g[0]
    equal(L@L.T,10*eye(32))
    for i,h in enumerate(g):
        equal(L@h@L.T,2*sum(x*y for x,y in zip(K[:,i],g,strict=True)))
    T=K@rates(c)@K.T
    H=L@F@L.T
    equal(T%5); equal(H%2)
    T//=5; H//=2
    D,M,C,_=matrices(T,H)
    # Curvature gives upper bounds. A rotated real projection realizes them.
    Y=L@sum(conjugate_pair(s) for s in V if sum(s)==-3 or dot(s,c)==0)
    n=count(c)
    assert rank(Y)==n
    equal(D@Y)
    for m in M:
        equal(D@m@Y)
        for k in M:equal(k@m@Y)
    tests=np.vstack(list(curvature(D,M,T)))
    upper=32-rank(tests)
    if upper>n:
        tests=np.vstack([tests]+[tests@m for m in [D]+M])
    assert 32-rank(tests)==n
    d,m,_,_=matrices(T,-H)
    other=32-rank(np.vstack(list(curvature(d,m,T))))
    assert other<n
    print("real spin curvature",c,"first",upper,"exact",n,"reversed flux upper",other)


if __name__=="__main__":
    exterior()
    field_and_spin()
    for c in [(2,-2,1,-1,0),(-2,-2,2,3,-1),(3,1,-3,4,-5),
              (1,2,3,4,-10),(1,-1,-1,-1,2),(1,1,-1,-1,0),(1,-1,0,0,0)]:
        spin(c)

