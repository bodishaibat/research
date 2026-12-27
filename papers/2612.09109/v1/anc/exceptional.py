"""Explicit Chevalley tables, folds and distinguished triples for KS19.

Uses only Python integers and Fraction. A failed rank is never used to
exclude a label. The upper bound is purely combinatorial.
"""
from collections import Counter, deque
from fractions import Fraction as F
from itertools import product, combinations
from math import prod


def addto(d, k, x):
    v = d.get(k, 0) + x
    if v:
        d[k] = v
    else:
        d.pop(k, None)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def tr(A):
    return list(map(list, zip(*A)))


def signed(x):
    return tuple(-v for v in x)


def generator_check(C, generators, dim):
    # Check generator derivations on all basis pairs. Their kernels of
    # the cyclic Jacobi expression extend to brackets of derivations.
    n = 0
    for g in generators:
        for i, j in combinations(range(dim), 2):
            d = {}
            for a, b, c in ((g, i, j), (i, j, g), (j, g, i)):
                for s, u in C[b][c].items():
                    for t, v in C[a][s].items():
                        addto(d, t, u*v)
            if d:
                raise AssertionError((g, i, j, d))
            n += 1
    return n


def diagram(n):
    # D4 or E6,7,8. A spine of n-1 nodes with a final pendant.
    center = 1 if n == 4 else 2
    edges = [(i, i+1) for i in range(n-2)] + [(center, n-1)]
    C = [[2*int(i == j) for i in range(n)] for j in range(n)]
    for i, j in edges:
        C[i][j] = C[j][i] = -1
    # Orient the lower-triangular part of the cocycle by the bipartition.
    outer = {i for i in range(n-1) if (i-center) % 2 == 0}
    edges = [(i, j) if i in outer else (j, i) for i, j in edges]
    return C, edges


def simply_laced(n):
    C, edges = diagram(n)
    simple = [tuple(int(i == j) for i in range(n)) for j in range(n)]
    roots = simple[:]
    seen = set(roots)
    for v in roots:
        for i in range(n):
            w = list(v)
            w[i] -= dot(C[i], v)
            w = tuple(w)
            if w not in seen:
                seen.add(w)
                roots.append(w)
    roots = sorted(roots)
    assert len(roots) == {4:24, 6:72, 7:126, 8:240}[n]
    assert all(min(v) >= 0 or max(v) <= 0 for v in roots)
    idx = {v: n+i for i, v in enumerate(roots)}
    d = n + len(roots)
    L = [[{} for _ in range(d)] for _ in range(d)]

    def setbr(i, j, z):
        assert i != j and not L[i][j]
        L[i][j] = dict(z)
        L[j][i] = {t:-v for t, v in z.items()}

    for v, j in idx.items():
        for i in range(n):
            if (value := dot(C[i], v)):
                setbr(i, j, {j:value})
    for x, y in combinations(roots, 2):
        i, j = idx[x], idx[y]
        z = tuple(a+b for a, b in zip(x, y))
        if not any(z):
            setbr(i, j, {k:-a for k, a in enumerate(x) if a})
        elif z in idx:
            parity = dot(x, y) + sum(x[p]*y[q] for p, q in edges)
            setbr(i, j, {idx[z]: (-1)**(parity % 2)})
    gens = [idx[v] for v in simple] + [idx[signed(v)] for v in simple]
    # Verify generation rather than relying on a dimension coincidence.
    reach = set(gens) | set(range(n))
    for v in simple:
        assert L[idx[v]][idx[signed(v)]] == {v.index(1):-1}
    while True:
        new = reach | {k for i in reach for j in gens for k in L[i][j] if k >= n}
        if new == reach:
            break
        reach = new
    assert len(reach) == d
    count = generator_check(L, gens, d)
    i, j = idx[simple[0]], idx[simple[1]]
    assert L[i][j]
    for pair in ((i,j), (j,i)):
        u, v = pair
        L[u][v] = {x:-y for x,y in L[u][v].items()}
    try:
        generator_check(L, gens, d)
    except AssertionError:
        pass
    else:
        raise AssertionError("Bad cocycle sign was missed")
    for u,v in ((i,j),(j,i)):
        L[u][v] = {x:-y for x,y in L[u][v].items()}
    print("ADE", n, "dimension", d, "generator Jacobi tests", count,
          "one reversed sign detected")
    return n, roots, L


def fold(data, blocks):
    n, roots, L = data
    order = [0]*n
    assert sorted(p for B in blocks for p in B) == list(range(n))
    for B in blocks:
        for i, j in zip(B, B[1:]+B[:1]):
            order[i] = j
    ids = {v:n+i for i, v in enumerate(roots)}
    perm = order[:]
    for v in roots:
        w = [0]*n
        for i in range(n):
            w[order[i]] = v[i]
        perm.append(ids[tuple(w)])
    d = len(perm)
    for i in range(d):
        for j in range(d):
            assert L[perm[i]][perm[j]] == {perm[k]:a for k,a in L[i][j].items()}
    orbits = []
    seen = set()
    for i in range(n,d):
        if i in seen:
            continue
        orb = [i]
        while perm[orb[-1]] != i:
            orb.append(perm[orb[-1]])
        seen.update(orb)
        v = roots[i-n]
        w = tuple(sum(v[j] for j in B) for B in blocks)
        orbits.append((w,orb))
    orbits.sort()
    R = [w for w,_ in orbits]
    assert len(R) == len(set(R))
    bases = blocks + [orb for _,orb in orbits]
    which = {u:i for i,B in enumerate(bases) for u in B}
    def bracket(B,C):
        value = {}
        for i in B:
            for j in C:
                for u,c in L[i][j].items():
                    addto(value,u,c)
        out = {which[u]:v for u,v in value.items()}
        assert value == {u:v for i,v in out.items() for u in bases[i]}
        return out
    return len(blocks), R, [[bracket(i,j) for j in bases] for i in bases]


def solve(A, b):
    # Rational elimination; product of pivots with swaps is the determinant.
    m = len(A)
    assert len(b) == m and all(len(row) == m for row in A)
    T = [[F(x) for x in row]+[F(t)] for row,t in zip(A,b)]
    det = F(1)
    for i in range(m):
        pivot = next((j for j in range(i,m) if T[j][i]), None)
        if pivot is None:
            return 0,None
        if pivot != i:
            T[pivot],T[i] = T[i],T[pivot]
            det = -det
        p = T[i][i]
        det *= p
        T[i] = [x/p for x in T[i]]
        for j in range(m):
            if j != i and (s := T[j][i]):
                T[j] = [x-s*y for x,y in zip(T[j], T[i])]
    return det,[row[-1] for row in T]


def bi(x,y,L):
    out = {}
    for i,a in x.items():
        for j,b in y.items():
            for u,c in L[i][j].items():
                addto(out,u,a*b*c)
    return out


def mat(e, source, target, L):
    return [[sum(a*L[i][j].get(k,0) for i,a in e.items())
             for j in source] for k in target]


def unit(n,j):
    return tuple(int(i == j) for i in range(n))


def run(T, data):
    n,R,L = data
    d = n+len(R)
    assert d == {"G2":14,"F4":52,"E6":78,"E7":133,"E8":248}[T]
    indices = [n+R.index(unit(n,j)) for j in range(n)]
    A = [[L[i][j].get(j,0) for j in indices] for i in range(n)]
    for i in range(n):
        for j,v in enumerate(R,n):
            a = dot(A[i],v)
            assert L[i][j] == ({j:a} if a else {})
    print(T, "Cartan", A)
    # This check tests that all label values in the table genuinely have
    # the asserted eigenvalues, including after folding.
    accepted = []
    equal_count = 0
    Rp = [v for v in R if min(v)>=0]
    for marking in product((0,1,2), repeat=n):
        freq = Counter(dot(marking,v) for v in Rp)
        if freq[2] != n+2*freq[0]:
            continue
        equal_count += 1
        if any(freq[j]<freq[j+2] for j in range(1, max(freq))):
            continue
        grades = [0]*n+[dot(marking,v) for v in R]
        A0,A2,Am2 = [[i for i,g in enumerate(grades) if g==a] for a in (0,2,-2)]
        assert len(A0)==len(A2)==len(Am2)
        _,h = solve(tr(A),marking)
        H = {i:a for i,a in enumerate(h) if a}
        for seed in range(1,200):
            # Trial coefficients in the indicated sorted root basis.
            state = seed
            vec = []
            for j in A2:
                state = (48271*state) % 2147483647
                vec.append(state % 17-8)
            e = {j:c for j,c in zip(A2,vec) if c}
            det,_ = solve(mat(e,A0,A2,L),[0]*len(A2))
            if det:
                break
        assert det, (T,marking,"missing certificate")
        detf,fvec = solve(mat(e,Am2,A0,L),[H.get(k,0) for k in A0])
        assert detf
        f = {j:c for j,c in zip(Am2,fvec) if c}
        assert bi(e,f,L)==H
        assert bi(H,e,L)=={j:2*c for j,c in e.items()}
        assert bi(H,f,L)=={j:-2*c for j,c in f.items()}
        code=''.join(map(str,marking))
        print(" ",code,"size",len(A0),"det",det,"dual",detf,
              "seed",seed,"e",','.join(map(str,vec)))
        print("   h",','.join(map(str,h)), "f",','.join(map(str,fvec)))
        accepted.append(marking)
    print(T,3**n,"tested",equal_count,"equal",len(accepted),"exact sl2 certificates")
    assert len(accepted)=={"G2":2,"F4":4,"E6":3,"E7":6,"E8":11}[T]
    if T=="E6":
        assert all(x[:5]==x[4::-1] for x in accepted)
        print("E6 reflection fixes every distinguished label")


if __name__=="__main__":
    d4 = simply_laced(4)
    e6 = simply_laced(6)
    run("G2",fold(d4,[[1],[0,2,3]]))
    run("F4",fold(e6,[[5],[2],[1,3],[0,4]]))
    run("E6",e6)
    for n in (7,8):
        run("E"+str(n),simply_laced(n))

