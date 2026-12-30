"""Independent NW8 and QC reconstruction. Python 3.10+, standard library.

Use the 7 left octonion products to construct real Clifford matrices.
Differentiate each covector slot of each triple by the stated parallel
rotation. Compare to the two choices of sign, keeping W fixed.
No numerical tolerances, precomputed spin tables, or external data.
"""
from itertools import combinations
from math import gcd


class Mat(tuple):
    def __new__(cls, rows):
        return super().__new__(cls, tuple(tuple(row) for row in rows))

    @property
    def t(self):
        return Mat(zip(*self, strict=True))

    def __add__(self, b):
        if b==0:
            return self
        return Mat(tuple(x+y for x,y in zip(r,s,strict=True)) for r,s in zip(self,b,strict=True))

    __radd__ = __add__

    def __sub__(self, b):
        return self+(-1)*b

    def __neg__(self):
        return -1*self

    def __mul__(self, n):
        assert type(n)==int
        return Mat([x*n for x in r] for r in self)

    __rmul__=__mul__

    def __matmul__(self, b):
        assert len(self[0])==len(b)
        rows=[]
        for r in self:
            y=[0]*len(b[0])
            for c,u in zip(r,b,strict=True):
                if c:
                    for i,x in enumerate(u):
                        y[i]+=c*x
            rows.append(y)
        return Mat(rows)

    def div(self, n):
        assert all(x%n==0 for r in self for x in r)
        return Mat(tuple(x//n for x in r) for r in self)

    def trace(self):
        return sum(r[i] for i,r in enumerate(self))


def eye(n):
    return Mat(tuple(int(i==j) for i in range(n)) for j in range(n))


def left(i):
    A=[[0]*8 for _ in range(8)]
    A[i+1][0]=1
    A[0][i+1]=-1
    for j in range(7):
        a,b,c=j,(j+1)%7,(j+3)%7
        for u,v,w in [(a,b,c),(b,c,a),(c,a,b)]:
            if u==i:
                A[w+1][v+1]=1
                A[v+1][w+1]=-1
    return Mat(A)


def tensor(A,B):
    return Mat(tuple(x*y for x in a for y in b) for a in A for b in B)


def times(*items):
    t=items[0]
    for x in items[1:]:
        t=t@x
    return t


X=Mat([[0,1],[1,0]])
Z=Mat([[1,0],[0,-1]])
I=eye(16)
O=0*I
axes=range(1,10)
vec=[tensor(X,eye(8))]+[tensor(X@Z,left(j)) for j in range(7)]
ninth=times(*vec)
assert ninth in (tensor(Z,eye(8)),-tensor(Z,eye(8)))
g=dict(zip(axes,vec+[ninth],strict=True))
for i in axes:
    assert g[i].t==g[i]
    for j in axes:
        assert g[i]@g[j]+g[j]@g[i]==2*int(i==j)*I
assert times(*g.values())==I


def blade(string):
    return times(*(g[int(x)] for x in string))


def rank(blocks):
    """Exact row elimination with primitive integral representatives."""
    piv={}
    for A in blocks:
        for row in A:
            v=row
            for j,r in piv.items():
                if v[j]:
                    v=[a*r[j]-v[j]*b for a,b in zip(v,r,strict=True)]
                    z=gcd(*v)
                    if z>1:
                        v=[a//z for a in v]
            if any(v):
                j=next(i for i,a in enumerate(v) if a)
                piv[j]=v
    return len(piv)


def sym(diag,off=None):
    M=[[int(i==j)*x for j in axes] for i,x in zip(axes,diag,strict=True)]
    for (i,j),v in (off or {}).items():
        M[i-1][j-1]=M[j-1][i-1]=v
    return Mat(M)


def gram(D):
    return sum((x.t@x for x in D),O)


def comm(A,B):
    return A@B-B@A


def connection(F,R,M):
    """All input pairs of indices are row, column, exactly as in (2)."""
    assert M.t==M and M.trace()==18*sum(x*x for x in F.values())
    assert all(i<j for i,j in R)
    R=Mat([[R.get((i,j),0)-R.get((j,i),0) for j in axes] for i in axes])
    # Column i is the derivative of e_i. Differentiate each of 3 slots.
    d={i:sum((R[j-1][i-1]*g[j] for j in axes),O) for i in axes}
    T=sum((x*blade(abc) for abc,x in F.items()),O)
    derivative=O
    for abc,x in F.items():
        i,j,k=map(int,abc)
        derivative+=x*(d[i]@g[j]@g[k]+g[i]@d[j]@g[k]+g[i]@g[j]@d[k])
    twiceS=sum((R[i-1][j-1]*(g[i]@g[j]) for i,j in combinations(axes,2)),O)
    assert all(comm(twiceS,g[i])==2*d[i] for i in axes)
    W=T-twiceS
    assert W.t==-W and T.t==-T
    assert 2*derivative==-comm(W-T,T)==comm(T-W,T)
    direct=[]
    wrong=[]
    for i in axes:
        b=(g[i]@T+3*T@g[i]).div(2)
        row=g[i]@derivative+3*derivative@g[i]
        def reversed(phi):
            D=comm(phi,T)
            return -(g[i]@D+3*D@g[i]).div(2)
        assert row==reversed(W-T) and -row==reversed(T-W)
        mass=sum((M[j-1][i-1]*g[j] for j in axes),O)
        fixed=b@T+3*T@b+2*mass
        direct.append(fixed+row)
        wrong.append(fixed-row)
    return direct,wrong,W,T,R,derivative


def chain(rows,W):
    current=rows.copy()
    out=[16-rank(current)]
    for step in range(1,17):
        rows=[u@W for u in rows]
        current+=rows
        out.append(16-rank(current))
        if out[-1]==out[-2]:
            return out
    raise ValueError("transport did not stabilize")


def nw8():
    F={"379":-1,"578":1}
    R={(1,5):-1,(2,6):1,(3,7):-2,(4,8):1,(6,9):1}
    M=sym([2,2,5,2,5,2,8,5,5],{(2,9):-3})
    rows,bad,W,T,R,dt=connection(F,R,M)
    assert (comm(R,M))[0][4]==-3
    assert rank([dt])>0
    A,B,C,D=map(blade,("1234","1256","2358","9"))
    P=times(I-D,I-A,I-B,I-C)
    assert P.t==P and P@P==16*P and P.trace()==16
    G=gram(rows)
    G0=gram(bad)
    assert W@P==O and G@P==O and all(z@P==O for z in rows)
    assert G==144*(8*I+4*D+A+B+C+A@B@C)
    assert A@B@C==-blade("2468")
    assert W==blade("15")-blade("26")+2*blade("37")-blade("48")-blade("69")+T
    assert rank(rows)==15 and rank(bad)==16 and (G0@P).trace()==16*2016
    m=[]
    H=I
    for i in range(1,6):
        H=H@G
        n,t=divmod(H.trace(),576**i)
        assert t==0
        m.append(n)
    assert m==[32,84,248,780,2552]
    print("NW8 direct slots and W-T ranks",rank(rows),"reversed T-W",rank(bad))
    print("trace G P*", (G@P).trace()//16,"reversed",(G0@P).trace()//16)
    print("correct moments",m,"transport",chain(rows,W),"[R,M]15",comm(R,M)[0][4])
    print("direct derivative is the negative commutator of W-T with T divided by 2")


def controls():
    f={"125":1,"138":-1,"147":1,"237":-1,"248":-1,"345":2,"358":-1,"367":-1}
    M=sym([36,36,9,9,45,18,18,18,9],{(1,5):-18,(2,6):-18,(3,7):-9,(4,8):9})
    R={(6,9):-3}
    rows,bad,W,T,_,_=connection(f,R,M)
    assert chain(rows,W)==[3,3] and rank(rows+[W])==13 and rank(bad)==16
    print("(54) direct",chain(rows,W),"reversed",chain(bad,W))
    f={"123":1,"125":1,"478":1}
    M=sym([9,9,6,6,6,3,6,6,3],{(1,8):3,(3,5):3,(2,7):-3,(3,4):-3,(4,5):-3})
    R={(i,9):-1 for i in (3,4,6)}
    rows,bad,W,T,_,_=connection(f,R,M)
    assert chain(rows,W)==[4,2,2]
    assert chain(bad,W)==[4,2,2] and rank(rows+bad)==16
    print("(55) direct",chain(rows,W),"reversed",chain(bad,W),"intersection nullity",16-rank(rows+bad))
    theta=blade("6789")
    assert theta.t==theta and theta@theta==I and theta.trace()==0
    for t in range(-2,3):
        for b in range(-2,3):
            f={"345":t,"167":b,"189":b}
            M=sym([t*t]*2+[4*t*t]*3+[t*t+9*b*b]*4)
            R={(1,2):-t}
            rows,bad,W,T,R,d=connection(f,R,M)
            assert gram(rows)==576*(t*t*b*b+2*b**4)*(I-theta)
            assert W@(I+theta)==O
            assert gram(bad)==576*(t*t*b*b*I+2*b**4*(I-theta))
            assert comm(R,M)==0*M and (d.t@d).trace()==16*2*t*t*b*b
    print("(56)-(57) both coefficient identities by 25-point interpolation")
    f={"123":-3,"145":1,"167":-1,"246":-1,"257":-1,"347":-1,"356":1}
    M=sym([36]*7+[9]*2)
    rows,bad,W,T,_,d=connection(f,{},M)
    assert rows==bad and d==O
    P=(25*I+T@T).div(1)
    assert P@P==16*P and P.trace()==160 and gram(rows)==3456*(16*I-P)
    assert chain(rows,W)==[10,10]
    print("(42) parallel, both identical",chain(rows,W))


if __name__=='__main__':
    assert __debug__
    nw8()
    controls()
