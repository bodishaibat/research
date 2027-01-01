"""Independent real Clifford-algebra check of a rotating M-theory wave.
Brinkmann parallel frame. Arbitrary-size integers, no choice of spin basis.
Uses the volume +1 irreducible quotient of Cl(9,0), optional opposite sign.
Run as a standalone Python 3.10+ program. No external packages.
"""
from functools import lru_cache
from fractions import Fraction as Q

FULL = 511
VOL = 1


@lru_cache(None)
def blade(a, b, volume):
    n = sum((b & ((1 << i)-1)).bit_count() for i in range(9) if (a>>i) & 1)
    s = (-1)**n
    c = a ^ b
    if c.bit_count() >= 5:
        # e_c = volume * inverse(e_{full-c}) / sign in e_c e_{full-c}
        m = FULL ^ c
        inversions = sum((m & ((1 << i)-1)).bit_count() for i in range(9) if (c>>i) & 1)
        degree = m.bit_count()
        s *= volume * (-1)**(inversions+degree*(degree-1)//2)
        c = m
    return c, s


class C(dict):
    def __init__(self, a=0):
        if isinstance(a, (int,Q)):
            a = {0:a}
        super().__init__((k,v) for k,v in a.items() if v)

    def __add__(self, a):
        d = self.copy()
        for k,v in C(a).items():
            d[k] = d.get(k,0) + v
        return C(d)

    __radd__ = __add__

    def __mul__(self, a):
        if isinstance(a, (int,Q)):
            return C({k:a*v for k,v in self.items()})
        d = {}
        for k,v in self.items():
            for m,w in a.items():
                j,s = blade(k,m,VOL)
                d[j] = d.get(j,0) + s*v*w
        return C(d)

    def __rmul__(self,a):
        return C(a)*self

    def __neg__(self):
        return self*(-1)

    def __sub__(self,a):
        return self + (-a)

    def __rsub__(self,a):
        return (-self) + a

    def star(self):
        return C({k: (-1)**(k.bit_count()//2)*v for k,v in self.items()})

    def trace(self):
        return 16*self.get(0,0)

    def divide(self,n):
        assert all(v % n == 0 for v in self.values()), (self,n)
        return C({k:v//n for k,v in self.items()})

    def __repr__(self):
        return str({''.join(str(i+1) for i in range(9) if k&(1<<i)) or 'I':v
                    for k,v in sorted(self.items())})


def word(*idx):
    p = C(1)
    for i in idx:
        p = p * C({1<<(i-1):1})
    return p


def comm(a,b):
    return a*b-b*a


def sample():
    # M is positive in ds^2=2du dv - y^t M(u) y du^2 + |dy|^2.
    M = [[a if i==j else -3 if {i,j}=={2,9} else 0
          for j in range(1,10)] for i,a in enumerate((2,2,5,2,5,2,8,5,5),1)]
    f = {(1,5):1,(2,6):-1,(3,7):2,(4,8):-1,(6,9):-1}
    F = {(3,7,9):-1,(5,7,8):1}
    return M,f,F


def connection(M, f, F, orient=1):
    T = sum((v*word(*k) for k,v in F.items()), C())
    phi = sum((v*word(*k) for k,v in f.items()), C())
    e = [word(i) for i in range(1,10)]
    # T(u)=exp(-u phi/2) T exp(u phi/2) in parallel coordinates.
    twice_derivative = -orient*comm(phi,T)
    D = []
    for row,a in zip(M,e):
        B = (a*T+3*T*a).divide(2)
        dB = (a*twice_derivative+3*twice_derivative*a).divide(2)
        D.append(dB+B*T+3*T*B+2*sum(t*b for t,b in zip(row,e)))
    return D,T+orient*phi


def gram(D):
    return sum((d.star()*d for d in D),C())


def moments(a, count=16):
    x = C(1)
    out = []
    for j in range(count):
        x = x * a
        out.append(x.trace())
    return out


def charpoly(a):
    c = [1]
    t = moments(a)
    for n in range(1,17):
        val = -sum(c[n-j]*t[j-1] for j in range(1,n+1))
        assert val % n == 0
        c.append(val//n)
    return c


def nullity(a):
    return 16-max(j for j,c in enumerate(charpoly(a)) if c)


def prove():
    global VOL
    VOL = 1
    e = [word(i) for i in range(1,10)]
    assert word(*range(1,10)) == C(1)
    for i,a in enumerate(e):
        for j,b in enumerate(e):
            assert a*b+b*a == C(2*int(i==j))
    # Adjoints and consistency of reduction by volume on all generator actions.
    for j in range(512):
        if j.bit_count() > 4:
            continue
        x = C({j:1})
        for a in e:
            assert (x*a).star()==a*x.star()
            for b in e:
                assert (a*x)*b == a*(x*b) and (x*a)*b == x*(a*b)
    M,f,F = sample()
    assert sum(row[i] for i,row in enumerate(M)) == 18*sum(v*v for v in F.values())
    D,W = connection(M,f,F)
    G = gram(D)*Q(1,24**2)
    assert G==G.star()
    print('Gram divided by 144',(G*4).divide(1))
    L=[word(9),word(1,2,3,4),word(1,2,5,6),word(2,3,5,8),-word(2,4,6,8)]
    assert all(a*a==C(1) and a.star()==a and all(a*b==b*a for b in L) for a in L)
    assert L[1]*L[2]*L[3] == L[4]
    assert 4*G==8+4*L[0]+sum(L[1:])
    print('moments 1 through 5',moments(G,5))
    print('twice rotating spin derivative',W)
    coeff = [1,6,2,6,1]
    for j,m in enumerate(moments(G,5),1):
        assert m == sum(n*i**j for i,n in enumerate(coeff))
    projectors = []
    for j in range(5):
        p=C(1)
        h=1
        for i in range(5):
            if i!=j:
                p=p*(G-i)
                h*=j-i
        assert p*(G-j)==C() and p*p==p*h
        assert p.trace()==h*coeff[j]
        projectors.append(p*Q(1,h))
    assert sum(projectors)==C(1)
    P=projectors[0]
    print('16 times extra projector', (P*16).divide(1))
    assert 16*P==(1-L[0])*(1-L[1])*(1-L[2])*(1-L[3])
    assert P==P.star() and P*P==P and P.trace()==1
    assert W*P==C() and all(a*P==C() for a in D)
    print('parallel spinor count',16+nullity(G))
    # Controls. Inversion of rotation and orientation must be distinguished.
    for vol in (1,-1):
        VOL=vol
        for direction in (1,0,-1):
            D,W=connection(M,f,F,direction)
            a=gram(D)
            b=gram(D+[x*W for x in D])
            print('volume',vol,'rotation',direction,'instantaneous',nullity(a),
                  'survive first derivative',nullity(b))
    VOL=1
    M[0][0]+=1
    M[1][1]-=1
    D,W=connection(M,f,F)
    assert nullity(gram(D))==0
    print('traceless shift fails the extra spinor test')


if __name__=='__main__':
    prove()
