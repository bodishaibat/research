"""Two finite character computations for so(8). Run with Python 3.9+.

No numerical linear algebra or external dependencies. Checks the two
finite sets used in the subtraction, independently of the spectral limit.
"""
from itertools import permutations, product
from collections import Counter

def partitions(n, bound=8):
    if not n:
        yield ()
    for k in range(min(n, bound), 0, -1):
        for rest in partitions(n-k, k):
            yield (k,) + rest

def labels(part):
    # Even-dimensional modules carry a skew form.
    if any(k % 2 == 0 and m % 2 for k, m in Counter(part).items()):
        return
    weights = sorted((j for k in part for j in range(k-1, -k, -2)),
                     reverse=True)
    a,b,c,d = weights[:4]
    # The D4 Weyl group allows even sign changes only. A zero coordinate
    # removes this distinction. Keep both orbits for very even partitions.
    for t in sorted({d, -d}):
        yield (a-b, b-c, c-t, c+t)

classes = {}
for part in partitions(8):
    for label in labels(part):
        assert label not in classes and set(label) <= {0, 1, 2}
        classes[label] = part
dist = {l for l,p in classes.items() if len(set(p)) == len(p)
        and all(k % 2 for k in p)}
assert set(classes[l] for l in dist) == {(7,1), (5,3)}

# Classify standard Levis up to the Weyl group. The orbit key is the
# lexicographically least sorted root subsystem. First generate the
# subsystem by reflections in its simple roots.
simple = ((1,-1,0,0), (0,1,-1,0), (0,0,1,-1), (0,0,1,1))
signs = tuple(s for s in product((-1,1), repeat=4) if s.count(-1)%2 == 0)
weyl = tuple((p,s) for p in permutations(range(4)) for s in signs)
assert len(weyl) == 192
def levi_key(nodes):
    base = tuple(simple[i] for i in nodes)
    roots = set(base)
    todo = list(base)
    while todo:
        x = todo.pop()
        for a in base:
            dot = sum(u*v for u,v in zip(a,x))
            y = tuple(u-dot*v for u,v in zip(x,a))
            if y not in roots:
                todo.append(y)
                roots.add(y)
    def translated(p, s):
        return tuple(sorted(tuple(s[i]*x[p[i]] for i in range(4))
                            for x in roots))
    return min(translated(p,s) for p,s in weyl)

proper = {}
for mask in range(15):
    nodes = frozenset(i for i in range(4) if mask & (1 << i))
    proper[nodes] = levi_key(nodes)
assert Counter(len(k) for k in set(proper.values())) == {
    0:1, 2:1, 4:3, 6:2, 12:3}

# Use all diagram symmetries. Index 1 is the trivalent vertex.
seen = {}
for order in permutations((0,2,3)):
    p = (order[0],1,order[1],order[2])
    def act(label):
        return tuple(label[i] for i in p)
    assert {act(l) for l in classes} == set(classes)
    assert {act(l) for l in dist} == dist
    move = {}
    for nodes, key in proper.items():
        other = proper[frozenset(p[i] for i in nodes)]
        assert move.setdefault(key, other) == other
    assert set(move.values()) == set(move)
    fixed = sum(act(l) == l for l in classes)
    escaping = sum(move[k] == k for k in move)
    residual = fixed-escaping
    assert residual == sum(act(l) == l for l in dist)
    moved = sum(i != p[i] for i in range(4))
    row = (fixed, escaping, residual)
    assert seen.setdefault(moved, row) == row
assert seen == {0:(12,10,2), 2:(8,6,2), 3:(6,4,2)}
for m in (0,2,3):
    print(('identity' if m == 0 else str(m)+'-cycle'), *seen[m])
# Twisting the proper-channel action by the sign character preserves its
# dimension but changes the transposition trace. The resulting difference
# cannot be the character of a two-dimensional unitary representation.
wrong = seen[2][0] + seen[2][1]
assert wrong == 14 and wrong > seen[0][2]
print('Sign twist rejected. Transposition trace', wrong, 'exceeds dimension 2.')
