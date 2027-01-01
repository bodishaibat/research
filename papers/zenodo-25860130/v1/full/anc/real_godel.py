"""Real spacetime spin connection controls for TC, GD. Python 3 and NumPy.

Derive necessary constraints from all infinitesimal loops, with no
assumption that a solution is time-independent or supported on signs.
Independently build solutions by an exact linear polynomial in the
frame coordinates. Every expected dimension has a matching lower and
upper bound. The separate angular calculation uses a spin weight basis.
"""
from itertools import combinations, product
from math import prod
import numpy as np

from godel import MODELS


def eye(n):
    return np.eye(n, dtype=np.int64)


def equal(x, y=0):
    assert np.all(x == y)


def octonion(i):
    A = 0*eye(8)
    A[i+1,0] = 1
    A[0,i+1] = -1
    for j in range(7):
        a,b,c = j,(j+1)%7,(j+3)%7
        for u,v,w in [(a,b,c),(b,c,a),(c,a,b)]:
            if u == i:
                A[w+1,v+1] = 1
                A[v+1,w+1] = -1
    equal(A, -A.T)
    return A


def gamma():
    X = np.array([[0,1],[1,0]],dtype=np.int64)
    Z = np.diag([1,-1]).astype(np.int64)
    eight = [np.kron(X,eye(8))] + [np.kron(X@Z,octonion(i)) for i in range(7)]
    nine = eight + [np.kron(Z,eye(8))]
    return [np.kron(X,x) for x in nine] + [np.kron(Z,eye(16))]


g = gamma()
one = eye(32)


def blade(ids):
    H = one
    for i in ids:
        H = H@g[i]
    return H


J = -blade(range(10))
equal(J@J,-one)
equal(J.T,-J)
for i,x in enumerate(g):
    equal(x.T,x)
    equal((J@x).T,J@x)
    for j,y in enumerate(g):
        equal(x@y+y@x,2*(i==j)*one)


def rank(matrix, p=65537):
    """Exact rank modulo p gives a lower bound on the rational rank."""
    A = np.array(matrix,dtype=np.int64) % p
    h = 0
    for j in range(A.shape[1]):
        sel = np.flatnonzero(A[h:,j])
        if len(sel):
            k = h+sel[0]
            A[[h,k]] = A[[k,h]]
            A[h] = (A[h]*pow(int(A[h,j]), -1, p))%p
            A[h+1:] = (A[h+1:] - A[h+1:,j:j+1]*A[h])%p
            h += 1
    return h


def rates(c):
    T = 0*eye(10)
    for i,x in enumerate(c):
        T[2*i+1,2*i]=-x
        T[2*i,2*i+1]=x
    return T


def matrices(T, F):
    """All connection coefficients multiplied by 24."""
    C = 12*sum(T[j,i]*g[j]@g[i] for i,j in combinations(range(10),2))
    D = J@F-3*F@J-C
    X = [sum(T[k,j]*g[k] for k in range(10)) for j in range(10)]
    for x,y in zip(g,X,strict=True):
        equal(C@x-x@C,24*y)
    beta = [x@F-3*F@x for x in g]
    M = [b-12*J@y for b,y in zip(beta,X,strict=True)]
    return D,M,C,beta


def curvature(D,M,T):
    for m in M:
        yield D@m-m@D
    for i,j in combinations(range(10),2):
        yield M[j]@M[i]-M[i]@M[j]-48*T[j,i]*D


def small_orthogonal_kernel(A, N):
    # Find integral null vectors by a direct reduction on rows.
    A = A.copy()
    h = 0
    piv = []
    for j in range(32):
        sel = np.flatnonzero(A[h:,j])
        if not len(sel):
            continue
        k = h+sel[0]
        A[[h,k]] = A[[k,h]]
        assert abs(A).max() < 2**29
        a = A[h].copy()
        A = A[h,j]*A-A[:,j:j+1]*a
        A[h] = a
        d = np.gcd.reduce(A,axis=1)
        A //= np.maximum(d,1)[:,None]
        piv.append(j)
        h += 1
    assert h == 32-N
    assert abs(A).max() < 2**22
    # In this representation the pivot entries only need small denominators.
    K = np.zeros((32,N),dtype=np.int64)
    for n,f in enumerate(sorted(set(range(32))-set(piv))):
        v = K[:,n]
        v[f] = 1
        for i,j in enumerate(piv):
            assert max(abs(v)) < 2**22
            a = A[i,j]
            b = -A[i,f]*v[f]
            d = np.gcd(a,b)
            v *= a//d
            v[j] = b//d
    assert abs(K).max() < 1000
    equal(A@K)
    return K


def loops():
    for name,c,a,n in MODELS:
        T = rates(c)
        f = sum(v*blade([2*i,2*i+1,2*j,2*j+1])
                for v,(i,j) in zip(a,combinations(range(5),2),strict=True))
        for sign in [1,-1]:
            D,M,C,beta = matrices(T, sign*f)
            A = np.vstack(list(curvature(D,M,T)))
            upper = 32-rank(A)
            if sign==1:
                K = small_orthogonal_kernel(D,n)
                equal(D@K)
                equal(A@K)
                for m in M:
                    equal(D@m@K)
                    for l in M:
                        equal(l@m@K)
                assert rank(K)==n
            target = n if sign==1 else 0
            if upper>target:
                # One derivative of each loop, as needed.
                assert abs(A).max()<2**24
                A = np.vstack([A]+[A@m for m in [D]+M])
                prolonged = 32-rank(A)
            else:
                prolonged = upper
            assert prolonged==target
            print(name,"flux sign",sign,"loop upper bound",upper,
                  "with derivatives",prolonged,"explicit lower bound",target)


# Projectors onto the realifications of a conjugate pair of sign lines.
def conjugate_pair(s):
    u = blade([1,0])
    P = one
    for j in range(1,5):
        P = P@(one-s[0]*s[j]*u@blade([2*j+1,2*j]))
    equal(P,P.T)
    equal(P@P,16*P)
    equal(np.trace(P),32)
    for i in range(5):
        equal(blade([2*i+1,2*i])@P,prod(s)*s[i]*J@P)
    return P


def lift_and_derivative():
    signs = [s for s in product((1,-1),repeat=5) if prod(s)==1]
    P = np.array([conjugate_pair(s) for s in signs])
    equal(P.sum(0),16*one)
    cases = 0
    total = 0
    T = rates([2,1,0,6,-5])
    T[4,6] = -4
    T[6,4] = 4
    for k in (3,4):
        for ids in combinations(range(10),k):
            G = blade(ids)
            # F=B_t-t wedge E_t, TC5 convention.
            F = -J@G if k==3 else G
            B,E = (0*one,4*G) if k==3 else (-2*J@G,0*one)
            D,M,C,beta = matrices(T,F)
            equal(D,B+E-C)
            for x,m in zip(g,M,strict=True):
                # Twice 24 times M = 48 V - 24 J Gamma(x) D_unscaled
                V = -J@(3*B+C)@x+(3*J@(x@E+E@x))//2
                equal(2*m,V-J@x@D)
                total += 1
            A = [J@g[2*i+1]@beta[2*i] for i in range(5)]
            def diag(K):
                Z = (K+K.T).reshape(1,1024)@P.reshape(16,1024).T
                equal(Z%32)
                return (Z//32).reshape(-1)
            h = diag(J@D)//2
            b = diag(-J@B)//2
            w = diag(-J@C)//2
            equal(h,w-b)
            for i,K in enumerate(A):
                angular = diag(K)
                for r,s in enumerate(signs):
                    j = signs.index(tuple(q if y==i else -q for y,q in enumerate(s)))
                    equal(angular[r],s[i]*(b[r]-3*b[j]))
                    # Negative TC19 plus the omitted constant and the h_s term.
                    equal(angular[r],s[i]*(4*w[r]-h[r]+3*h[j])-72*T[2*i+1,2*i])
            cases += 1
    print("lift identities",total,"individual angular expectations",cases*5*len(P))


def jordan():
    pairs = list(combinations(range(4),2))
    for shape,p1,p2 in [((2,1,1),1,2),((2,2),2,2),((3,1),2,4),((4,),3,4)]:
        u = [i for i in range(1,4) if i not in [sum(shape[:i]) for i in range(len(shape))]]
        B = 0*eye(4)
        B[[j-1 for j in u],u] = 1
        L = np.kron(B,eye(4))+np.kron(eye(4),B)
        Y = np.column_stack([eye(16)[:,4*i+j]-eye(16)[:,4*j+i] for i,j in pairs])
        K = (L@Y)[[4*i+j for i,j in pairs]]
        equal(L@Y,Y@K)
        n1,n2 = 4-p1,6-p2
        equal(B@small_square(B,n1))
        equal(K@small_square(K,n2))
        assert rank(B)==p1 and rank(K)==p2
        print("Jordan",shape,"ranks",p1,p2,"electric rank",2*(2*p1+p2))


def small_square(B,n):
    A = eye(32)
    k = B.shape[0]
    A[:k,:k] = B
    X = small_orthogonal_kernel(A,n)[:k]
    assert rank(X)==n
    return X


if __name__ == "__main__":
    loops()
    jordan()
    lift_and_derivative()
