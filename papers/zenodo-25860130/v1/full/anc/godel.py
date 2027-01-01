"""Exact sign checks for local diagonal Goedel backgrounds. No dependencies."""
from itertools import product, combinations, permutations
from math import gcd, prod
from collections import Counter, defaultdict
from fractions import Fraction as F

S = list(product((1,-1), repeat=5))
V = [s for s in S if prod(s) == 1]
J = list(range(5))
PAIRS = list(combinations(J,2))

# Harmark & Takayanagi, hep-th/0301206, (2.44), (2.59) s=-1, (2.80)
MODELS = [
    ("G5", (1,1,0,0,0), (0,-2,-2,-2,-2,-2,-2,0,0,0), 20),
    ("G9", (1,1,1,-1,0), (4,0,0,-2,0,0,-2,4,-2,2), 20),
    ("G11",(2,1,1,1,1), (-6,2,2,2,0,0,0,4,4,4), 18),
]


def dot(s,t):
    return sum(a*b for a,b in zip(s,t,strict=True))


def flip(s,i):
    return tuple(-x if j==i else x for j,x in enumerate(s))


def step(s,i):
    return tuple(x if j==i else -x for j,x in enumerate(s))


def maxwell(c,f):
    # Check every independent bosonic equation in (2.24),(2.26).
    A=dict(zip(PAIRS,f,strict=True))
    def a(i,j):
        return A[min(i,j),max(i,j)]
    for i in J:
        j,k,l,m=[b for b in J if b!=i]
        assert sum(a(i,y)**2 for y in J if y!=i) == 4*(c[i]**2+dot(c,c))
        assert -2*sum(a(i,y)*c[y] for y in J if y!=i) == a(j,k)*a(l,m)+a(j,l)*a(k,m)+a(j,m)*a(k,l)


def proof_case(name,c,f,N):
    maxwell(c,f)
    def w(s):
        return -6*dot(c,s)                     # 12 w
    def b(s):
        return prod(s)*sum(v*s[i]*s[j] for v,(i,j) in zip(f,PAIRS,strict=True)) # 12 b
    def m(s,i):
        return prod(s)*(-12*c[i]*s[i]-b(s)-3*b(flip(s,i))) # 24 m
    W=[s for s in S if w(s)==b(s)]
    assert len(W)==N
    assert all(not m(s,i) or flip(s,i) in W for s in W for i in J)
    assert all(not m(s,i)*m(flip(s,i),j) for s in W for i in J for j in J)
    D=[s for s in V if w(s)!=b(s)]
    assert all(3*b(s)==-w(s) for s in D)
    assert sum(3*(b(s)-w(s))**2 for s in V)==4*sum(w(s)**2 for s in V)
    d=sorted(sum(step(s,i) in D for i in J) for s in D)
    trace=[sum(s[i]*(b(s)+3*b(flip(s,i))) for s in W) for i in J]
    flips=[sum(flip(s,i) in W for s in W) for i in J]
    assert all(trace[i]==-12*c[i]*(N-2*flips[i]) for i in J)
    print(name,"N",N,"degrees",d,"U overlaps",flips,"12 times angular sums",trace)
    # Reverse only the flux. Exact upper bound from the central condition
    # and stability under the ten spatial matrices.
    A={s for s in S if w(s)==-b(s)}
    old=len(A)
    while True:
        B={s for s in A if all(flip(s,i) in A or -12*c[i]*s[i]+b(s)+3*b(flip(s,i))==0 for i in J)}
        if B==A:
            break
        A=B
    print("flux sign alone, center kernel",old,"stable upper bound",len(A))
    assert len(A)<N
    return tuple(sorted(V.index(s) for s in D))


def null_rows(M):
    """Return an integer basis over Q by exact row operations."""
    rows=[]
    for w in M:
        x=tuple(w)
        for k,y in rows:
            if x[k]:
                t=tuple(y[k]*a-x[k]*b for a,b in zip(x,y,strict=True))
                g=gcd(*t)
                x=tuple(a//(g or 1) for a in t)
        if any(x):
            j=next(i for i,u in enumerate(x) if u)
            rows.append((j,x))
    base=[]
    for free in range(5):
        if all(free!=j for j,_ in rows):
            x=tuple(int(j==free) for j in J)
            for j,y in reversed(rows):
                # Rescale known coordinates and insert the pivot entry.
                u=dot(x,y)
                x=tuple(a*y[j] if i!=j else -u for i,a in enumerate(x))
                g=gcd(*x)
                x=tuple(a//g for a in x)
            assert all(dot(x,r)==0 for r in M) and any(x)
            base.append(x)
    return base


def orbit(seed):
    return {tuple(sorted(V.index(tuple(V[i][p[j]]*w[j] for j in J)) for i in seed))
            for p in permutations(J) for w in V}


def finite_check(examples):
    families={name:orbit(seed) for name,seed in examples.items()}
    assert all(not x.intersection(y) for x,y in combinations(families.values(),2))
    n=Counter()
    chosen=defaultdict(set)
    for k in range(1,8):
        for other in combinations(range(1,16),k-1):
            I=(0,)+other
            A=[V[i] for i in I]
            M=[[sum(s[i]*s[j] for s in A)-12*int(i==j) for j in J] for i in J]
            M.append([sum(s[i] for s in A) for i in J])
            K=null_rows(M)
            n["seen"]+=1
            if not K or any(all(dot(s,x)==0 for x in K) for s in A):
                continue
            assert len(K)==1
            c=K[0]
            live=[s for s in V if s not in A and dot(s,c)]
            conflicts=sum(dot(s,t)==-3 for s,t in combinations(live,2))
            if conflicts:
                assert len(I)==4 and conflicts==24
                n["conflict"]+=1
            else:
                name,=[key for key,F0 in families.items() if I in F0]
                chosen[name].add(I)
                n[name]+=1
                # Independent integral inversion of the flux.
                b=[(2 if s in A else -6)*dot(s,c) for s in V]
                f=[F(sum(s[i]*s[j]*v for s,v in zip(V,b,strict=True)),16) for i,j in PAIRS]
                maxwell(c,f)
    print("orbits", {k:len(u) for k,u in families.items()})
    print("through all-positive",dict(sorted(n.items())))
    assert n=={"seen":9949,"conflict":10,"G11":140,"G9":90,"G5":30}
    for name,F0 in families.items():
        assert chosen[name]=={u for u in F0 if 0 in u}


if __name__=="__main__":
    seeds={s[0]:proof_case(*s) for s in MODELS}
    finite_check(seeds)
