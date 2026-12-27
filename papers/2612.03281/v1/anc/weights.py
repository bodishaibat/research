"""Weyl weights, normal jets and the five-point Gram determinant."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, factorial as f, prod
if not __debug__: raise RuntimeError("Keep assertions enabled.")
# Instead of a cochain reduction, use the 16 signed choices for a parabolic
# of type B4, in doubled rho coordinates. For the strictly decreasing
# representative the compact positive difference roots remain positive.
r=(7,5,3,1)
H=Counter()
for signs in product((-1,1),repeat=4):
    z=sorted((i*j for i,j in zip(r,signs)),reverse=True)
    b=sum(i<0 for i in z)+sum(i+j<0 for i,j in combinations(z,2))
    w=(sum(r)-sum(z))//2
    d=prod(Q(z[i]-z[j],2*(j-i)) for i,j in combinations(range(4),2))
    assert d.denominator==1
    H[b,w]+=int(d)
expected={(0, 0): 1, (1, 1): 4, (2, 3): 20, (3, 4): 20, (3, 5): 36, (4, 6): 64, (4, 7): 20, (5, 8): 90, (6, 9): 20, (6, 10): 64, (7, 11): 36, (7, 12): 20, (8, 13): 20, (9, 15): 4, (10, 16): 1}
assert H==expected and all(w<=2*b-1 or not b for b,w in H)
print('Levi dimensions by Weyl cosets',sorted(H.items()))
# A sorted shifted dominant list, or a list made dominant by swapping
# adjacent entries. Work from a',b' and length to partitions, ignoring
# the spin restriction. Escapes with r>d ruled out in the normal-derivative argument.
for n,orders in ((6,[11,13,14,15]),(7,[14])):
    found=[];bad=[]; tests=0
    s=n-4
    for d in orders:
        for k in range(1,d+1):
            e=2*k if n==6 else 2
            for a in range(-2*s, d+2*s+1):
                b=d-k-a
                K=2*(a-b)+4*s
                if not 0<=K<=8*s:continue
                x,y=a-e,b-e
                for lam in product(range(9),repeat=s):
                    if list(lam)!=sorted(lam,reverse=True) or sum(lam)!=K:continue
                    tests+=1
                    high=[x-8,x-8,*(-l for l in reversed(lam)),-y,-y]
                    if high==sorted(high,reverse=True):found.append((d,k,lam,x,y))
                    if n==7:
                        high[1]-=1;high[-2]+=1
                        adj=[z-i for i,z in enumerate(high)]
                        for j in range(n-1):
                            test=adj.copy()
                            if test[j]>=test[j+1]:continue
                            test[j],test[j+1]=test[j+1],test[j]
                            if all(v>u for v,u in zip(test,test[1:])):bad.append((d,k,lam,j))
    assert not bad
    assert tests=={6:664,7:595}[n]
    assert sorted(found)==({6:[(13,1,(4,4),4,4),(15,1,(4,4),5,5),(15,1,(5,3),5,5)],
                            7:[(14,2,(4,4,4),4,4)]}[n])
    print('jet',n,tests,'dominant',sorted(found),'H1',bad if n==7 else 'unused')
# Character of the standard module with sign and its tensor square.
def sgn(p):return (-1)**sum(a>b for a,b in combinations(p,2))
def std(p):return sum(i==a for i,a in enumerate(p))-1
for n in (6,7):
    v=[sum((sgn(p)**sign)*std(p)**(2*(n-6)) for p in permutations(range(n))) for sign in (1,0)]
    assert v==[0,f(n)]
    print('invariants with and without determinant sign',n,0,1)
# Polynomial identity for the five-momentum determinant and discriminant.
# D has degree <=4 in each of a,b,c,d,e, discriminant at most 6.
def gram(a,b,c,d,e):
    z=-a-b-c-d-e
    rows=((0,a,b,c),(a,0,d,e),(b,d,0,z),(c,e,z,0))
    return sum(sgn(p)*prod(r[i] for r,i in zip(rows,p)) for p in permutations(range(4)))
for a,b,c,d in product(range(-3,4),repeat=4):
    t=a*(a+b+c+d)+c*d
    A=(a+b)**2;B=2*(a+b)*t-4*b*c*d
    assert B*B-4*A*t*t==-16*a*b*c*d*(a+b+c)*(a+b+d)
    if max(map(abs,(a,b,c,d)))<=2:
        for e in range(-2,3):assert gram(a,b,c,d,e)==A*e*e+B*e+t*t
print('Gram determinant and discriminant agree by polynomial interpolation.')
