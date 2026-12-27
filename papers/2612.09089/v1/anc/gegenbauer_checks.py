"""Exact finite certificate for the eleven-dimensional angular test.

The integer polynomial is the first-exit numerator of a specialization
of the Bessel method in Chen and Yin, arXiv:2608.25183.
"""
from fractions import Fraction as F
from math import factorial
from collections import defaultdict


class Poly:
    # Sparse integer polynomials in three nonnegative slack variables.
    def __init__(self,x=0):
        self.terms=({(0,0,0):x} if x else {}) if isinstance(x,int) else x
    def __add__(self,y):
        t=self.terms.copy()
        for k,v in (y if isinstance(y,Poly) else Poly(y)).terms.items():
            t[k]=t.get(k,0)+v
            if not t[k]:del t[k]
        return Poly(t)
    __radd__=__add__
    def __neg__(self):
        return Poly({k:-v for k,v in self.terms.items()})
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        x=defaultdict(int)
        if not isinstance(y,Poly):y=Poly(y)
        for (a,b,c),v in self.terms.items():
            for (i,j,k),w in y.terms.items():
                x[a+i,b+j,c+k]+=v*w
        return Poly({k:v for k,v in x.items() if v})
    __rmul__=__mul__


def parameters(c,j,l):
    def D(d):
        return 4*(l-d)*(l-d+j+4)
    def M(d,a):
        Q=l-d-a
        return c*c+c*((4*d+4*a-7)*a-1)-4*Q*(Q+j+4)
    return D,M


def first_exit(s,q,j):
    l=s+q
    D,M=parameters(j+2*l+1,j,l)
    r=(2*s+2)*(2*s+1)
    return (720*D(1)*D(2)*M(0,s)+60*r*M(0,1)*D(2)*M(1,s-1)
           +r*(2*s)*(2*s-1)*(2*M(0,2)*D(1)+5*M(0,1)*M(1,1))*M(2,s-2))


def finite_polynomials():
    x,y,z=Poly({(1,0,0):1}),Poly({(0,1,0):1}),Poly({(0,0,1):1})
    for tag,s,q,j in (("s>=3, j>=1",x+3,y,z+1),("s>=5",x+5,y,z),
                      ("s=3, q>=3",3,y+3,z),("s=4, q>=2",4,y+2,z)):
        coeff=first_exit(s,q,j).terms
        assert min(coeff.values())>0
        assert ((0,0,0) not in coeff)==(tag=="s>=3, j>=1")
        print(f"exit polynomial 720 P, {tag}: terms={len(coeff)}, min={min(coeff.values())}, constant={coeff.get((0,0,0),0)}, sum={sum(coeff.values())}")
    assert first_exit(3,2,0)<0 and first_exit(4,1,0)<0
    print("exit polynomial outside the asserted region: negatives at (3,2,0),(4,1,0)")


def scalar(n,power):
    # Multiplication in the C_j^4 basis, independent of the Bessel recurrence.
    c=[1]
    for _ in range(power):
        for a in range(1,n):
            new=[0]*(len(c)+1)
            for j,v in enumerate(c):
                b=F(n*v,2*j+8)
                new[j+1]+=b*(j+1)
                if j:new[j-1]+=b*(j+7)
                new[j]+=v*(n-2*a)
            c=new
    return c


def bessel(n,j):
    l=(n-1-j)//2
    assert n==j+2*l+1
    D,M=parameters(n,j,l)
    h=[1]
    for p in range(1,l+1):
        d=l-p
        h.append(sum(F(2**(2*a+1)*M(d,a),factorial(2*a+2))*h[p-a] for a in range(1,p+1))/D(d))
    return h[l]*F(factorial(n-1)*6*n**j,2**j*factorial(j+3))


def angular():
    failures=[]
    for n in range(1,26):
        c=scalar(n,1)
        for j,v in enumerate(c):
            if (n-1-j)%2:
                assert v==0
            else:
                assert v==bessel(n,j)
                if v<0:failures.append((n,j))
        if n<=11:
            sq=scalar(n,2)
            assert all(v>0 if j%2==0 else v==0 for j,v in enumerate(sq))
    assert failures==[(3,0),(5,0),(6,1),(7,0),(9,0),(11,0)]
    print("D=11 open scalar negatives through 25",failures)
    print("D=11 squared scalar residues at levels 1..11: every allowed even spin positive")


if __name__=="__main__":
    finite_polynomials()
    angular()
