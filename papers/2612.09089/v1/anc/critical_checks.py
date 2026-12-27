"""Exact replay of the first-pole graviton dimension test, with no dependencies."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


def k_axis(i,a,b,j,c,l):
    assert a!=i and b!=i and c!=j and l!=j
    det=0
    if len({i,a,b})==3 and {i,a,b}=={j,c,l}:
        det=1 if (j,c,l) in ((i,a,b),(a,b,i),(b,i,a)) else -1
    return ((int(i==j)-1)*(a==b)*(c==l)
            +2*((a==c and b==l)+(a==l and b==c))
            +2*(a==b and c==i and l==i)
            +2*(c==l and a==j and b==j)+2*det)


def four():
    for d in range(3,15):
        def axis(i,j,trace):
            ans=0
            left=[a for a in range(d+1) if a!=i]
            right=[a for a in range(d+1) if a!=j]
            for a,b in product(left,repeat=2):
                for c,l in product(right,repeat=2):
                    ans+=(d*(a==b)-1)*(1 if trace else d*(c==l)-1)*k_axis(i,a,b,j,c,l)**2
            return ans
        diag=axis(0,0,False)
        off=axis(0,1,False)
        assert diag==16*d*d*(d-1) and off==d*d*(d-1)*(d+7)
        assert 2*(diag-off)==2*d*d*(d-1)*(9-d)
        assert axis(0,0,True)==0 and axis(0,1,True)==d*d*(d-1)
        if 8<=d<=10:
            print(f"pure pairs at D={d+2}: diagonal {diag}, off-diagonal {off}, squared difference {2*(diag-off)}")
    r=10
    k2=F((r-2)*(r+4),4*r)
    k3=F((r-2)*(r-3),2)
    k23=F(3*(r-3)*(r+2),2*r)
    c=F(9,r)-1
    assert 2*c+(1-F(6,r))**2/k2+4/k3==0
    assert 4*(c+(3-F(9,r))**2/k23)==1


# Integer momenta six times the physical ones, D=11, position 0 is time.
def basis(a):
    return tuple(int(j==a) for j in range(11))


def add(x,y):
    return tuple(a+b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


@lru_cache(None)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))-2*x[0]*y[0]


@lru_cache(None)
def pair(leg1,leg2):
    p,u=leg1
    q,v=leg2
    K=add(p,q)
    a,b,c=dot(u,v),2*dot(q,u),-2*dot(p,v)
    V=tuple(a*(p0-q0)+b*v0+c*u0 for p0,q0,u0,v0 in zip(p,q,u,v))
    assert dot(K,V)==0 and dot(K,K)
    return K,V,dot(K,K)


def trees(legs):
    """Return separately cubic and quartic contributions, in the physical units."""
    cur=[pair(legs[i],legs[(i+1)%5]) for i in range(5)]
    cub=quart=0
    for i in range(5):
        p,u,D=cur[i]
        q,v,E=cur[(i+2)%5]
        k,w=legs[(i+4)%5]
        a=legs[(i+2)%5][1]
        b=legs[(i+3)%5][1]
        assert add(add(p,q),k)==(0,)*11
        cub+=F(dot(u,v)*dot(w,sub(p,q))+dot(v,w)*dot(u,sub(q,k))+dot(w,u)*dot(v,sub(k,p)),D*E)
        quart+=F(2*dot(u,b)*dot(a,w)-dot(u,a)*dot(b,w)-dot(u,w)*dot(a,b),D)
    return 6*cub,6*quart


def R(legs):
    def s(i,j):
        return F(dot(legs[i-1][0],legs[j-1][0]),72)
    a,b,c,d,e=s(1,2),s(1,3),s(2,3),s(2,4),s(3,4)
    B=b+c
    assert a==-1 and b==c==F(1,4)
    assert (d,e) in ((F(1,3),-F(1,6)),(F(5,12),-F(1,3)))
    y1=sum(trees(legs))
    y2=sum(trees([legs[i] for i in (0,2,1,3,4)]))
    res=(c*(B+e)+d*B)*y1+b*d*y2
    # Compare directly with disk residues times the inverse field matrix.
    h=(B-1)/(B+e)
    v=c-1+d*h
    assert h*res==-(v*a*B+a*b)*y1-(v*a*b+b*(a+c))*y2
    return res


def sample(i):
    def p(*pairs):
        return tuple(dict(pairs).get(a,0) for a in range(11))
    return [p((0,6),(i,6)),p((0,6),(i,-6)),p((0,-3),(3,-3)),
            p((0,-4),(4,-4)),p((0,-5),(3,3),(4,4))]


def five():
    expected={1:[121,72,45,36,40,36,36,72],2:[13,72,45,0,40,0,72,72]}
    totals=[]
    wrong=0
    for i in (1,2):
        ps=sample(i)
        assert all(dot(p,p)==0 for p in ps)
        assert all(sum(v)==0 for v in zip(*ps))
        inputs=[a for a in range(1,11) if a!=i]
        scaled=[]
        total=0
        for L in product((1,5),(1,5),(1,6)):
            f=0
            for a,b in product(inputs,repeat=2):
                legs=list(zip(ps,map(basis,(a,b,*L))))
                assert all(dot(p,u)==0 for p,u in legs)
                rr=R(legs)
                rp=R(legs[:3]+legs[3:][::-1])
                assert 2*rp==-rr
                f+=(9*(a==b)-1)*rr*rp
                if rr:
                    for t in range(5):
                        gauge=legs[:]
                        gauge[t]=(ps[t],ps[t])
                        v,w=trees(gauge)
                        assert v+w==0
                        wrong+=int(v-w!=0)
            assert (324*f).denominator==1
            scaled.append(int(324*f))
            total+=(-1)**sum(j!=1 for j in L)*f
        assert scaled==expected[i]
        print(f"five gravitons, axis {i}, 324 f: {scaled}, signed sum {total}")
        totals.append(total)
    assert totals[0]-totals[1]==F(4,9) and wrong>0
    print(f"five gravitons: null-wave mixed response {totals[0]-totals[1]}, wrong quartic sign failed {wrong} Ward tests")


if __name__=="__main__":
    four()
    five()
