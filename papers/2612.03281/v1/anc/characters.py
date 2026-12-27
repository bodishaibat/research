"""Separate exact checks of the small flag calculation, using different bases.

This file does not import the primary certificate. Its only inputs from the
finite proof are the six/seven leg conventions and table entries to test.
"""
if not __debug__: raise RuntimeError("Enable Python assertions")
import itertools
import math
from collections import Counter, defaultdict
from functools import lru_cache

PRIME = 32003
assert all(PRIME % i for i in range(2, math.isqrt(PRIME)+1))

def invsign(sequence):
    return (-1)**sum(x>y for i,x in enumerate(sequence) for y in sequence[i+1:])

def order_sign(subset, bit):
    return -1 if (subset & (bit-1)).bit_count() % 2 else 1

def spin_operators(r):
    """Spin(7) acts on exterior forms in three variables, indexed from zero.

    Raise simple roots 1-2 and 2-3 by creation followed (as operators) by
    contraction, and the short root by creation times the parity operator.
    The zero-weight vector Clifford direction is parity. Its covariant skew
    matrix uses the invariant pairing via complementary subsets.
    """
    ops = [[] for _ in range(3+r)]
    for slot in range(r):
        for h in range(8):
            j = slot*8+h
            for a in (0,1):
                bit, other = 1<<a, 2<<a
                if not h&bit and h&other:
                    ops[a].append((1<<(j+bit-other),1<<j,1))
            if not h&4:
                ops[2].append((1<<(j+4),1<<j,(-1)**h.bit_count()))
            if slot:
                ops[slot+2].append((1<<(j-8),1<<j,1))
            c = h.bit_count()
            sign = invsign([i for i in range(3) if h>>i & 1]+[i for i in range(3) if not h>>i & 1])
            paired = (r-1-slot)*8+(7-h)
            assert paired != j
            if paired < j:
                ops[-1].append((1<<paired,1<<j,sign*(-1)**(c*(c+1)//2+c)))
    return ops

def zeros(shape):
    """Joint zero weight of three spin Cartans at a fixed GL slot weight."""
    choices = [list(itertools.combinations(range(8),d)) for d in shape]
    half = sum(shape)//2
    want = tuple(sum(1<<a for a in range(8) if a & (1<<i)) for i in range(3))
    selectors = [sum(mask<<(8*i) for i in range(len(shape))) for mask in want]
    for sets in itertools.product(*choices):
        x = sum(1<<(8*i+a) for i,t in enumerate(sets) for a in t)
        if all((x&mask).bit_count()==half for mask in selectors):
            yield x

def add_rows(basis, eqs):
    for eq in sorted(eqs, key=len):
        while eq:
            lead = max(eq)
            b = eq[lead]
            if lead not in basis:
                z = pow(b,-1,PRIME)
                basis[lead] = [(j,(v*z)%PRIME) for j,v in eq.items()]
                break
            for j,v in basis[lead]:
                t = (eq.get(j,0)-b*v)%PRIME
                if t:
                    eq[j] = t
                else:
                    eq.pop(j,None)

def test_shape(key):
    sh = tuple(map(int,key))
    ops = spin_operators(len(sh))
    masks = list(zeros(sh))
    eqs = defaultdict(dict)
    lower = defaultdict(dict)
    for idx,mask in enumerate(masks):
        for i,op in enumerate(ops):
            last = (i==len(ops)-1)
            for x,y,b in op:
                if mask&y and bool(mask&x)==last:
                    value = b*order_sign(mask,y)*order_sign(mask^y,x)
                    line = (lower if last else eqs)[i,mask^x^y]
                    assert idx not in line
                    line[idx] = value
    basis = {}
    add_rows(basis,eqs.values())
    before = len(masks)-len(basis)
    add_rows(basis,lower.values())
    after = len(masks)-len(basis)
    print("spin",key,len(masks),"kernel at most",before,"with rotation",after,flush=True)
    assert after == 0
    return before

if __name__ == "__main__":
    for k in "22 33 44 51 62 422 741 642 543 444".split():
        assert test_shape(k) == (2 if k in ("44","642","444") else 1)

# Alternative dimension count. Schur-Weyl reciprocity exchanges the row
# and column groups. Count a highest weight in the n-th symmetric or
# exterior power of Sym^q(C^l). Use an occupation number recursion.
def encode(t):
    return sum(x<<(6*i) for i,x in enumerate(t))

@lru_cache(None)
def occupation(n,l,q,odd):
    assert n*q + l < 64
    sym = [encode(Counter(c)[i] for i in range(l))
           for c in itertools.combinations_with_replacement(range(l),q)]
    rows = [Counter({0:1})]+[Counter() for _ in range(n)]
    for weight in sym:
        for i in (range(n,0,-1) if odd else range(1,n+1)):
            current = rows[i]
            for k,mult in rows[i-1].items():
                current[k+weight] += mult
    return rows[n]

def alt_mult(n,q,odd,shape):
    l = len(shape)
    assert sum(shape)==q*n
    weights = occupation(n,l,q,odd)
    s = 0
    for p in itertools.permutations(range(l)):
        t = [x-i+p[i] for i,x in enumerate(shape)]
        if min(t,default=0)>=0:
            s += invsign(p)*weights[encode(t)]
    return s

def alt_spin(row):
    # Count multiplicities in a different order. First remove GL_s-highest
    # weights by triangular subtraction using branching to GL_(s-1).
    r = len(row)
    return highest(r,sum(row))[row]

@lru_cache(None)
def kostka(lam,mu):
    if sum(lam) != sum(mu):
        return 0
    if len(lam)==1:
        return 1
    return sum(kostka(a,mu[:-1]) for a in itertools.product(*[
        range(lam[i+1],lam[i]+1) for i in range(len(lam)-1)]))

@lru_cache(None)
def tensor_coeff(row):
    """Constant term after multiplying by the B3 positive root factors."""
    base = [(0,0,0)]
    for i in range(3):
        v = tuple(2*int(j==i) for j in range(3))
        base.append(v)
        for j in range(i+1,3):
            for sign in (-2,2):
                base.append(tuple(x+sign*int(h==j) for h,x in enumerate(v)))
    def combine(a,b):
        out = Counter()
        for x,c in a.items():
            for y,d in b.items():
                out[x[0]+y[0],x[1]+y[1],x[2]+y[2]] += c*d
        return {v:c for v,c in out.items() if c}
    roots = {(0,0,0):1}
    for v in base[1:]:
        roots = combine(roots,{(0,0,0):1,v:-1})
    chars = {(0,0,0):1}
    for degree in row:
        char = Counter(tuple(map(sum,zip(*u))) if u else (0,0,0)
            for u in itertools.combinations(itertools.product((-1,1),repeat=3),degree))
        chars = combine(chars,char)
    return sum(x*chars.get(tuple(-a for a in v),0) for v,x in roots.items())

@lru_cache(None)
def highest(r,total):
    coeff = {}
    for inc in reversed(sorted(itertools.combinations_with_replacement(range(9),r),
                               key=lambda x:x[::-1])):
        if sum(inc) != total:
            continue
        mu = inc[::-1]
        coeff[mu] = tensor_coeff(mu)-sum(k*kostka(v,mu) for v,k in coeff.items())
        assert coeff[mu] >= 0
    return coeff

def alternative_table():
    results = {}
    for n,d in ((6,11),(6,13),(6,14),(6,15),(7,14)):
        for inc in itertools.combinations_with_replacement(range(9),n-4):
            for b in range(4,d+1):
                a = d-b
                if 2*a-2*b+4*(n-4) != sum(inc) or a+inc[0]<8 or b<inc[-1]:
                    continue
                shape = tuple(x for x in (d-8,d-8)+tuple(b-x for x in inc) if x)
                flag = alt_mult(n,b-4,b%2,shape)
                spin = alt_spin(inc[::-1])
                assert flag >= 0 and spin >= 0
                if flag and spin:
                    results[n,d,''.join(str(x) for x in inc[::-1])] = (flag,spin)
    reference = {}
    for n,d,rows in ((6,14,"22 44 62 66"),(6,15,"33 51 55 73"),
                      (7,14,"422 444 543 642 664 741")):
        for key in rows.split():
            reference[n,d,key] = (1+int(key in ("44","444")),
                                  1+int(key in ("44","444","642")))
    assert results == reference
    for k,v in sorted(results.items()):
        print("plethysm",*k,*v)
    print("PASS: alternative dimensions and spin contraction ranks.")

if __name__ == "__main__":
    alternative_table()
