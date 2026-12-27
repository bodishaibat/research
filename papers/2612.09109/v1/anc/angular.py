"""KS12 and KS13 character, Ward identity and mass controls. Integer checks."""
from collections import Counter
from itertools import product, combinations, combinations_with_replacement
from functools import reduce
from operator import matmul
import numpy as np
I = np.eye(16, dtype=np.int64)
def octonion_matrices():
    left = np.zeros((8,8,8),dtype=np.int64)
    left[0] = I[:8,:8]
    for a in range(1,8):
        left[a,a,0]=1
        left[a,0,a]=-1
    for a,b,c in [(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]:
        for i,j,k in [(a,b,c),(b,c,a),(c,a,b)]:
            left[i,k,j]=1
            left[i,j,k]=-1
    zero = 0*left[0]
    return [np.block([[zero,d],[d.T,zero]]) for d in left]+[np.diag([1]*8+[-1]*8)]
gamma = octonion_matrices()
for i,x in enumerate(gamma):
    assert np.array_equal(x,x.T)
    for j,y in enumerate(gamma):
        assert np.array_equal(x@y+y@x,2*(i==j)*I)


def plus(*args):
    return tuple(map(sum,zip(*args)))

def weights():
    z=(0,0,0,0)
    V=[z]+[tuple(s*4*int(i==j) for i in range(4)) for s in (-1,1) for j in range(4)]
    S=list(product((-2,2),repeat=4))
    # first sign positive, one of each opposite pair
    w=[(1,*a) for a in product((-1,1),repeat=3)]
    C=Counter({z:1})
    for a in w:
        nxt=Counter()
        for v,b in C.items():
            for sign in (-1,1):
                nxt[plus(v,[sign*p for p in a])]+=b
        C=nxt
    h=Counter(plus(*x) for x in combinations_with_replacement(V,2))
    h[z]-=1
    ext=Counter(plus(*x) for x in combinations(V,3))
    sp=Counter(plus(x,y) for x in V[1:] for y in S)
    assert C==h+ext+sp and sum(C.values())==256
    assert C!=h+ext+sp+Counter({z:1})
    print('Clifford multiplicities',sorted(Counter(C.values()).items()))
    print('Weights matched',len(C),'dimension',sum(C.values()),'parts',
          *(sum(y.values()) for y in (h,ext,sp)),'undeleted trace rejected')

def eq(A,B):
    assert np.array_equal(A,B)

def tests():
    g=gamma[:]
    if np.array_equal(reduce(matmul,g),-I):
        g[-1]=-g[-1]
    eq(reduce(matmul,g),I)
    p=list(combinations(range(9),2))
    t=list(combinations(range(9),3))
    T=g[0]@g[1]@g[2]
    s=[2]*3+[-1]*6
    # KS12. Multiply by 112. S(E_ab)=gamma_ab/2.
    for a,b in p:
        P=[7*((i==b)*g[a]-(i==a)*g[b])+
           (2*g[i]@g[a]@g[b] if i not in (a,b) else 0) for i in range(9)]
        eq(sum(x@y.T for x,y in zip(g,P)),-28*g[a]@g[b])
        tr=lambda x,y: int(np.sum(x*y))
        for i,y in enumerate(P):
            assert all(tr(y,x)==112*((j==a and i==b)-(j==b and i==a))
                       for j,x in enumerate(g))
            assert all(not tr(y,g[j]@g[k]) for j,k in p)
    print('Rotation identities',len(p),'generators')
    # KS13. Polarize all quadratic forms. 4 C = -3 T |u|^2 - 2 S(R).
    tests=list(I)+[a+b for a,b in combinations(I,2)]
    changed=0
    for u in tests:
        n=u@u
        x=np.stack([y@u for y in g])
        z=np.stack([v*y@T@u for v,y in zip(s,g)])
        R=x@z.T
        eq(R,-R.T)
        assert not np.any(R[:3,3:])
        P=x.T@z
        twoS=sum(R[i,j]*g[i]@g[j] for i,j in p)
        eq(2*(P-P.T),-3*T*n-twoS)
        changed+=int(not np.array_equal(2*(P-P.T),-3*T*n+twoS))
        for i,j,k in t:
            mix=sum((g[a]@g[b]@u)@z[c] for a,b,c in ((i,j,k),(j,k,i),(k,i,j)))
            assert -mix==(-6*n if (i,j,k)==(0,1,2) else 0)
    print('Spin sign and mixed cubic',len(t),'triples on',len(tests),
          'labels. Reversed rotation term failures',changed)
    assert changed
    pairs=[(0,1),(3,4),(5,6),(7,8)]
    B=[g[i]@g[j] for i,j in pairs]
    Q=reduce(matmul,[I-B[0]@v for v in B[1:]])
    assert Q.trace()==16
    eq(Q@Q,8*Q)
    eq(g[2]@Q,Q)
    A=0*I[:9,:9]
    for (i,j),a in zip(pairs,(-2,1,1,1)):
        A[i,j]=a
        A[j,i]=-a
    for i in range(9):
        for j in range(9):
            Y=Q.T@g[i]@g[j]@T@Q
            eq(s[j]*(Y+Y.T),2*A[i,j]*8*Q)
    print('Real fixed plane rank',Q.trace()//8,'rotation entries',
          [int(A[i,j]) for i,j in pairs])

if __name__=='__main__':
    weights()
    tests()

