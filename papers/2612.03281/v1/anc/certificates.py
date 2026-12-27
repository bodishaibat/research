"""Finite character and rank certificates for the short supervertex exclusion.

Python 3, standard library only. Run with assertions enabled. Ranks use a
single prime for lower bounds only. The character and highest-weight tests
are in characteristic zero. See the accompanying manuscript for the reduction.
"""
import math
from functools import cache
import itertools as it
from collections import Counter

@cache
def parts(n, m=100):
    if not n:
        return ((),)
    return tuple(((i,) + a for i in range(1, min(n, m) + 1) for a in parts(n - i, i)))

def sgn(pi):
    return (-1) ** sum((x > y for i, x in enumerate(pi) for y in pi[i + 1:]))

def wt(rem, l, k):
    """Remove the content of one cycle of length l from the Jacobi-Trudi row sums."""
    for x in range(min(k, rem[0] // l) + 1):
        yieldx = rem[0] - l * x
        if len(rem) > 1:
            for a in wt(rem[1:], l, k - x):
                yield ((yieldx,) + a)
        elif x == k:
            yield (yieldx,)

@cache
def table(rem, cyc, k):
    if len(cyc) == 0:
        return int(not any(rem))
    return sum((table(tuple(sorted(t, reverse=True)), cyc[1:], k) for t in wt2(rem, cyc[0], k)))

@cache
def wt2(rem, l, k):
    return tuple(wt(rem, l, k))

@cache
def trace(mu, k, cyc):
    """Balanced Schur character at a permutation of cycle type cyc."""
    if min(mu) < 0:
        return 0
    val = 0
    for pi in it.permutations(range(len(mu))):
        a = tuple((x + pi[i] - i for i, x in enumerate(mu)))
        if min(a) >= 0:
            val += sgn(pi) * table(tuple(sorted(a, reverse=True)), cyc, k)
    return val

def inv(mu, twist=0, team=6):
    assert sum(mu) % team == 0
    k = sum(mu) // team
    num = 0
    for cyc in parts(team):
        size = math.factorial(team) // math.prod(cyc) // math.prod((math.factorial(s) for s in Counter(cyc).values()))
        num += trace(tuple(mu), k, cyc) * size * (-1) ** (twist * (team - len(cyc)))
    assert num % math.factorial(team) == 0
    return num // math.factorial(team)

def wtFlag(n, d, row):
    assert len(row) == n - 4
    if sum(row) % 2:
        return
    s = sum(row) // 2 - 2 * (n - 4)
    if (d - s) % 2:
        return
    a = (d + s) // 2
    b = (d - s) // 2
    if a < 8 - row[-1] or b < row[0]:
        return
    mu = (a + b - 8, a + b - 8) + tuple((b - x for x in row[::-1]))
    return (mu, b)
sp = tuple(it.product([1, -1], repeat=3))
we3 = [(tuple(((5, 3, 1)[i] - a * b for i, (a, b) in enumerate(zip(pi, sigma)))), -sgn(pi) * math.prod(sigma)) for pi in it.permutations((1, 3, 5)) for sigma in sp]
Csp = [Counter((tuple(map(sum, zip(*s))) if s else (0, 0, 0) for s in it.combinations(sp, i))) for i in range(9)]

@cache
def charspin(row):
    if len(row) == 0:
        return {(0, 0, 0): 1}
    a, *row = row
    if a > 8 or a < 0:
        return {}
    d = Counter()
    for u, c in charspin(tuple(row)).items():
        for v, b in Csp[a].items():
            d[tuple((x + y for x, y in zip(u, v)))] += b * c
    return d

@cache
def minv(row):
    c = charspin(row)
    return sum((e * c.get(w, 0) for w, e in we3))

def dimsp(row):
    """Multiplicity of the Spin(7) singlet, using the dual Jacobi-Trudi identity."""
    return sum((sgn(pi) * minv(tuple(sorted((x + pi[i] - i for i, x in enumerate(row))))) for pi in it.permutations(range(len(row)))))


# Flag evaluations over F_65537.
P = 65537
I = 256

def dot(x, y):
    return sum((a * b for a, b in zip(x, y))) % P

def plus(x, y, a=1):
    return tuple(((b + a * c) % P for b, c in zip(x, y)))

def mul(x, a):
    return tuple((b * a % P for b in x))

def sample(n, seed):
    """Reduce a Gaussian-rational hyperbolic frame made by n+3 reflections."""
    state = seed
    L = [tuple((int(i == j) for i in range(n))) for j in range(n)]
    for _ in range(n + 3):
        w = []
        for j in range(n):
            state = (1103515245 * state + 12345) % 2 ** 31
            w.append(state % P)
        c = -2 * pow(dot(w, w), -1, P)
        L = [plus(v, w, dot(w, v) * c) for v in L]
    A = [plus(L[2 * i], L[2 * i + 1], I) for i in range(3)]
    B = [mul(plus(L[2 * i], L[2 * i + 1], -I), pow(2, -1, P)) for i in range(3)]
    T = A + L[6:] + [B[2], B[0], B[1]]
    perm = [n - 2, n - 1] + list(reversed(range(2, n - 2))) + [0, 1]
    assert all((dot(x, y) == int(perm[i] == j) for i, x in enumerate(T) for j, y in enumerate(T)))
    assert all((x or y for x, y in zip(T[0], T[1])))
    return tuple(T)

def det(t, rows):
    n = len(rows)
    x = [[t[j][i] for j in range(n)] for i in rows]
    ds = 1
    for i in range(n):
        if x[i][i] == 0:
            j = next((j for j in range(i + 1, n) if x[j][i]), None)
            if j is None:
                return 0
            ds *= -1
            x[j], x[i] = (x[i], x[j])
        a = x[i][i]
        ds = ds * a % P
        c = pow(a, -1, P)
        for j in range(i + 1, n):
            b = x[j][i] * c % P
            for k in range(i + 1, n):
                x[j][k] = (x[j][k] - b * x[i][k]) % P
    return ds % P

def minors(t):
    n = len(t)
    return {a: det(t, a) for j in range(2, n + 1) for a in it.combinations(range(n), j)}

@cache
def perms(n):
    return [(p, sgn(p)) for p in it.permutations(range(n))]

@cache
def col(n, t):
    d = {}
    for a in it.permutations(range(n), t):
        d[a] = (tuple(sorted(a)), sgn(a))
    return d

@cache
def orbit(n, L, b):
    """Orbit sum of products of left-justified minors. Sorting rows costs a sign."""
    d = Counter()
    cs = [col(n, len(a)) for a in L]
    for p, s in perms(n):
        h = s ** (b % 2)
        m = []
        for a, c in zip(L, cs):
            r, z = c[tuple((p[i] for i in a))]
            h *= z
            m.append(r)
        d[tuple(sorted(m))] += h
    return [(k, j) for k, j in d.items() if j]

def ev(m, L, b, n):
    return sum((j * math.prod((m[a] for a in k)) for k, j in orbit(n, L, b))) * pow(m[tuple(range(n))], -b, P) % P


# Exterior tensor calculations.
from collections import defaultdict

def gammas():
    m = {}
    for i in range(1, 8):
        m[i, 0] = (i, 1)
        m[i, i] = (0, -1)
    for u, v, w in [(1, 2, 3), (1, 4, 5), (1, 7, 6), (2, 4, 6), (2, 5, 7), (3, 4, 7), (3, 6, 5)]:
        for i, j, k in [(u, v, w), (v, w, u), (w, u, v)]:
            m[i, j] = (k, 1)
            m[j, i] = (k, -1)
    for i in range(1, 8):
        yield [(m[i, j][0], j, m[i, j][1]) for j in range(8)]
GS = list(gammas())

def reduce(c):
    """Sparse exterior vectors over Z, with bit i for the i-th generator."""
    return {m: x for m, x in c.items() if x}

def symadd(b, args):
    c = defaultdict(int, b)
    for v, x in args:
        for m, z in v.items():
            c[m] += x * z
    return reduce(c)

def sign(x, y):
    f = 0
    while x:
        f ^= (y & ((x & -x) - 1)).bit_count()
        x &= x - 1
    return 1 - 2 * (f % 2)

def wedge(x, y):
    d = defaultdict(int)
    for a, b in x.items():
        for c, f in y.items():
            if a & c:
                continue
            d[a | c] += sign(a, c) * b * f
    return reduce(d)

def bil(i, j, g=None):
    if g is None:
        g = [(a, a, 1) for a in range(8)]
    c = defaultdict(int)
    for a, b, v in g:
        x = 1 << (a + 8 * i)
        y = 1 << (b + 8 * j)
        if x != y:
            c[x | y] += (1 - 2 * (x > y)) * v
    return reduce(c)

def phi(t):
    d = defaultdict(int)
    for l in set(it.permutations(t)):
        i, j, k, q = l
        for g in GS:
            for m, b in wedge(bil(i, j, g), bil(k, q, g)).items():
                d[m] += b
    return reduce(d)

def op(c, ops, low=False):
    """Sum of coefficient times multiplication-contraction, or two contractions."""
    d = defaultdict(int)
    for i, j, v in ops:
        a, b = (1 << i, 1 << j)
        for m, x in c.items():
            if not (m & b) or bool(m & a) != low:
                continue
            r = m ^ b
            s = ((m & (b - 1)).bit_count() + (r & (a - 1)).bit_count()) % 2
            d[r ^ a] += x * v * (1 - 2 * s)
    return reduce(d)

def raising(c, i, j):
    return op(c, [(8 * i + a, 8 * j + a, 1) for a in range(8)])

def lower(c, r):
    return op(c, [(8 * i + a, 8 * (r - 1 - i) + b, v) for i in range(r) for a, b, v in GS[0]], True)

def project(c, row):
    """Integral polynomial in the raising-lowering operator. Verify highest weight exactly."""
    r = len(row)

    def cas(q):
        return sum((x * x - 2 * i * x for i, x in enumerate(q)))
    eig = set()
    for q0 in it.combinations_with_replacement(range(9), r):
        q = q0[::-1]
        if sum(q) == sum(row) and q != row and all((sum(q[:j]) >= sum(row[:j]) for j in range(1, r))) and dimsp(q):
            eig.add((cas(q) - cas(row)) // 2)
    for w in sorted(eig, reverse=True):
        pairs = it.combinations(range(r), 2)
        c = symadd({}, [(c, w)] + [(raising(raising(c, i, j), j, i), -1) for i, j in pairs])
        if not c:
            return {}
    assert not any((raising(c, i, i + 1) for i in range(r - 1)))
    return c

def raw(c):
    a = {0: 1}
    for t in c.split():
        i = tuple((int(x) for x in t))
        a = wedge(a, bil(*i) if len(t) == 2 else phi(i))
    return a

def rank(x, seen):
    while x:
        x = {m: b % P for m, b in x.items() if b % P}
        if not x:
            return False
        p = min(x)
        if p in seen:
            x = symadd(x, [(seen[p], -x[p])])
        else:
            seen[p] = symadd({}, [(x, pow(x[p], -1, P))])
            return True
    return False

# The keys are the row lengths of the residual polynomial representations.
# Each string in FLAG is one column tableau, with zero-based row indices.
FLAG = {
    "22": ("0123 0123 0145 0145 2345 2345",),
    "62": ("0123 012 012 345 345 45",),
    "44": ("0123 0123 0123 45 45 45", "0123 0124 0125 34 35 45"),
    "66": ("01 01 23 23 45 45",),
    "51": ("0123 0124 0134 015 235 245 345",),
    "33": ("0123 0123 0145 0145 2345 23 45",),
    "73": ("012 013 014 234 25 35 45",),
    "55": ("0123 0145 01 23 23 45 45",),
    "741": ("0123 0123 0123 456 456 456",),
    "422": ("01234 01234 01256 01256 3456 3456",),
    "642": ("01234 0123 0123 456 456 56",),
    "543": ("01234 01235 0123 456 46 56",),
    "444": ("01234 01234 01234 56 56 56", "01234 01235 01236 45 46 56"),
    "664": ("012 012 34 34 56 56",),
}

# Each term consists of bilinears and symmetrized four-forms in slots.
SPIN = {
    "22": ("01 01",),
    "33": ("01 01 01",),
    "44": ("01 01 01 01", "0000 1111"),
    "51": ("01 0000",),
    "62": ("01 01 0000",),
    "422": ("0000 12 12",),
    "741": ("0000 01 01 01 12",),
    "642": ("0000 1111 02 02", "0000 01 01 12 12"),
    "543": ("0000 01 12 12 12",),
    "444": ("0000 1111 2222", "0000 12 12 12 12"),
}

def shapes(n):
    return (v[::-1] for v in it.combinations_with_replacement(range(9), n-4))

def check_normal():
    for n in (6, 7):
        nonempty = []
        for d in range(11 if n == 6 else 10):
            for v in shapes(n):
                y = wtFlag(n, d, v)
                if y:
                    mu,b = y
                    nonempty.append((d, ''.join(map(str,v))))
                    if n == 6:
                        assert not inv(mu, b+1, 6)
                    else:
                        assert d == 8 and v == (4,4,4)
                if n == 7 and sum(v)%2 == 0:
                    s = sum(v)//2 - 6
                    if (d-s)%2:
                        continue
                    a, b = (d+s)//2, (d-s)//2
                    w = (a-8,a-9)+tuple(-u for u in v[::-1])+(1-b,-b)
                    shifted = [x-i for i,x in enumerate(w)]
                    if len(set(shifted)) == 7:
                        assert sum(x<y for i,x in enumerate(shifted) for y in shifted[i+1:]) != 1
        print("normal", n, "dominant weights", nonempty)
    print("six-leg sign and seven-leg H^1 tests passed")

def check_flags():
    used = set()
    for n,d in ((6,11),(6,13),(6,14),(6,15),(7,14)):
        ts = [minors(sample(n,seed)) for seed in (314,91)]
        count = 0
        for v in shapes(n):
            y = wtFlag(n,d,v)
            if not y:
                continue
            mu,b = y
            key = ''.join(map(str,v))
            mult, flavor = inv(mu,b,n), dimsp(v)
            assert mult >= 0 and flavor >= 0
            if mult*flavor == 0:
                continue
            count += mult*flavor
            assert len(FLAG[key]) == mult and key not in used
            used.add(key)
            images = []
            for tableau in FLAG[key]:
                L = tuple(tuple(map(int, u)) for u in tableau.split())
                assert tuple(map(len,L)) == tuple(sum(x>i for x in mu) for i in range(mu[0]))
                assert all(tuple(sorted(set(col))) == col for col in L)
                assert Counter(it.chain.from_iterable(L)) == Counter({i:b-4 for i in range(n)})
                images.append([ev(t,L,b,n) for t in ts])
            minor = images[0][0] if mult == 1 else (
                images[0][0]*images[1][1]-images[1][0]*images[0][1])
            assert minor%P
            print(n,d,key,"sections",mult,"flavors",flavor,"evaluation",images,"minor",minor%P)
        print("restriction dimension before stabilizer",n,d,count)
    assert used == set(FLAG)

def check_spin():
    def matrix(g):
        return [[sum(a for i,j,a in g if (i,j)==(u,v)) for v in range(8)] for u in range(8)]
    matrices = list(map(matrix,GS))
    for i,g in enumerate(matrices):
        for j,h in enumerate(matrices):
            for u,v in it.product(range(8),repeat=2):
                assert g[u][v] == -g[v][u]
                assert sum(g[u][a]*h[a][v]+h[u][a]*g[a][v] for a in range(8)) == -2*(i==j and u==v)
    for key in FLAG:
        if key not in SPIN:
            assert ''.join(str(8-int(x)) for x in key[::-1]) in SPIN
    for key, terms in SPIN.items():
        row = tuple(map(int,key))
        r = len(row)
        assert len(terms) == dimsp(row)
        seen = {}
        for t in terms:
            v = raw(t)
            assert v and all(tuple(((m>>(8*i))&255).bit_count() for i in range(r)) == row for m in v)
            h = project(v,row)
            image = lower(h,r)
            assert rank(image,seen)
            print("contraction",key,t,"support",len(h),len(image),"pivot",list(seen)[-1])
        assert len(seen) == dimsp(row)

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    assert all(P%q for q in range(2,math.isqrt(P)+1)) and I*I%P == P-1
    check_normal()
    check_flags()
    check_spin()
    print("PASS: exact character, normal derivative and stabilizer certificates.")
