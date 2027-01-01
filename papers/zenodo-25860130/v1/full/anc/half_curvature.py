"""HA41-43. A real Sp(2) bracket and curvature calculation over the rationals.

No exterior module, sign-row table or choice of a Killing superalgebra.
The models here are Riemannian test spaces, with no claim of supergravity lifts.
"""
from fractions import Fraction as F
from itertools import product

def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))

def scale(t,a):
    return tuple(t*x for x in a)

def conj(a):
    return (a[0],-a[1],-a[2],-a[3])

def times(a,b):
    x,y,z,t=a
    p,q,r,s=b
    return (x*p-y*q-z*r-t*s, x*q+y*p+z*s-t*r,
            x*r-y*s+z*p+t*q,x*s+y*r-z*q+t*p)

def matrix(a,b,c,d):
    return a+b+c+d

def mul(X,Y):
    a,b,c,d=(X[i:i+4] for i in range(0,16,4))
    e,f,g,h=(Y[i:i+4] for i in range(0,16,4))
    return matrix(plus(times(a,e),times(b,g)),plus(times(a,f),times(b,h)),
                  plus(times(c,e),times(d,g)),plus(times(c,f),times(d,h)))

def br(X,Y):
    return plus(mul(X,Y),scale(-1,mul(Y,X)))

def dot(X,Y):
    return sum(x*y for x,y in zip(X,Y,strict=True))

one,i,j,k=hs=[tuple(F(a==b) for b in range(4)) for a in range(4)]
zero=scale(0,one)
unit=matrix(one,zero,zero,one)
def alg(a=zero,v=zero,d=zero):
    return matrix(a,v,scale(-1,conj(v)),d)

# Tangent long, tangent short, Cartan, isotropy long.
basis=([alg(a=q) for q in (j,k)]+[alg(v=q) for q in hs]+
       [alg(a=i)]+[alg(d=q) for q in (i,j,k)])
norm=[dot(X,X) for X in basis]
assert norm==[1,1,2,2,2,2,1,1,1,1]
assert all(not dot(X,Y) for X in basis for Y in basis if X!=Y)
f=[[[dot(br(X,Y),Z)/n for Z,n in zip(basis,norm)] for Y in basis] for X in basis]
m=range(6)
h=range(6,10)

def curvature(x,z):
    # Koszul in the displayed non-unit basis. No triangle-scale formula is used.
    g=[a*b for a,b in zip(norm,[z,z,x,x,x,x])]
    def coef(a,b,c):
        return (g[c]*f[a][b][c]-g[a]*f[b][c][a]+g[b]*f[c][a][b])/(2*g[c])
    G=[[[coef(a,b,c) for c in m] for b in m] for a in m]
    def R(a,b,c,d):
        return (sum(G[b][c][q]*G[a][q][d]-G[a][c][q]*G[b][q][d]
                    -f[a][b][q]*G[q][c][d] for q in m)
                -sum(f[a][b][q]*f[q][c][d] for q in h))
    def ric(b,c):
        return sum(R(a,b,c,a) for a in m)
    assert all(not ric(b,c) for b,c in product(m,m) if b!=c)
    spectrum=[ric(b,b)/g[b] for b in m]
    scalar=sum(spectrum)
    assert scalar==8/z+24/x-2*z/(x*x)
    return scalar,spectrum

def homogeneous(x,z):
    # General formula A=(1-z/x) v^{-1}u v in the isotropy long plane.
    for s,t in [(1,0),(0,-1),(2,3)]:
        u=plus(scale(s,j),scale(t,k))
        for v in [zero]+hs+[(F(1),F(-2),F(3),F(-4))]:
            a=scale((1-z/x)/dot(v,v),times(times(conj(v),u),v)) if any(v) else zero
            X=alg(u,v,a)
            DX=alg(scale(z,u),scale(x,v))
            assert not any(br(X,DX))

def tr(X):
    a,b,c,d=(X[q:q+4] for q in range(0,16,4))
    return matrix(conj(a),conj(c),conj(b),conj(d))

def shifted(x,z,t):
    # t=b/R, rational unit circle. Allow square roots by scaling z globally.
    # Compare shifted orbit and the horizontal test via conjugation, not eigensystems.
    # Set h^2=z and use rational h from the caller.
    h0=F(t[0])
    b0=F(t[1])
    R=F(t[2])
    assert R>0 and h0>0 and h0*h0==z and R*R==z+b0*b0
    # Conjugate a long-root boundary output onto the first i-axis.
    A=plus(scale(b0,i),scale(h0,j))
    q=plus(scale(R,i),A)
    assert times(times(q,A),conj(q))==scale(dot(q,q)*R,i)
    # Conjugates on two orthogonal lines with signs + and -.
    a=R+b0
    b=h0
    g=matrix(scale(a,one),scale(-b,one),scale(b,one),scale(a,one))
    d=a*a+b*b
    assert mul(g,tr(g))==scale(d,unit)
    o1=scale(1/d,mul(mul(g,alg(a=scale(R,i))),tr(g)))
    o2=scale(1/d,mul(mul(g,alg(d=scale(-R,i))),tr(g)))
    # Both inputs are conjugate under Sp(2).
    exchange=matrix(zero,one,j,zero)
    assert mul(exchange,tr(exchange))==unit
    assert mul(mul(exchange,alg(a=scale(R,i))),tr(exchange))==alg(d=scale(-R,i))
    y=plus(scale(a*a/d,o1),scale(b*b/d,o2))
    assert y==alg(a=scale(b0,i),v=scale(h0/2,i))
    # A nonzero shift is not discarded by convexity.
    y0=scale(F(1,2),plus(o1,o2))
    assert (y0==y)==(b0==0)
    return dot(y[4:12],y[4:12])/x

for ratio in [F(1),F(2),F(9,4),F(4),F(16)]:
    x=F(1)
    z=ratio
    scalar,r=curvature(x,z)
    homogeneous(x,z)
    for b1 in [0,3,-3,15,-15]:
        # Same ratio, scaled to put h0 on a rational circle.
        R,h0=(1,1) if not b1 else ((5,4) if abs(b1)==3 else (17,8))
        test=shifted(F(h0*h0)/ratio,F(h0*h0),(h0,b1,R))
        assert test==ratio/2
    print("z/x",ratio,"scalar",scalar,"Ric(long,short)",r[0],r[2],
          "shifted test squared",test,"within",test<=1)
    if ratio==16:
        assert scalar<0 and test>1
    if ratio==F(9,4):
        assert scalar>0 and test>1
print("Exact quaternion brackets, homogeneous lifts and five time shifts per ratio passed.")
