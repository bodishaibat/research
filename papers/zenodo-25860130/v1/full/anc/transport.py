"""A common metric and first flux jet with two different Killing spinor counts.
Run with Python 3.10 or later in this directory, without -O.
The routine connection takes the negative of the rotation entries.
"""
from fractions import Fraction
from killing_clifford import C, word, connection, gram, comm

M = [[(5 if i <= 6 else 2) if i == j else
      (-3 if {i,j} == {3,4} else 0) for j in range(1,10)] for i in range(1,10)]
f = {(1,2,3):1,(4,5,6):1}
T = word(1,2,3) + word(4,5,6)
A, B, J = word(1,2,5,6), word(5,6,7,8), word(7,9)
P = (C(1)+A)*(C(1)+B)*Fraction(1,4)
assert comm(A,B) == C() and A*A == B*B == C(1)
assert P*P == P == P.star() and P.trace() == 4
assert comm(J,T) == C() and J*J == C(-1) and P*J*P == C()
assert sum(M[i][i] for i in range(9)) == 36
def evaluate(h):
    R = [[0]*9 for i in range(9)]
    R[2][8],R[3][8],R[6][8] = -1,-1,h
    for i in range(8):
        R[8][i] = -R[i][8]
    for i in range(9):
        for j in range(9):
            assert sum(M[i][k]*R[k][j]-R[i][k]*M[k][j] for k in range(9)) == 0
    return connection(M, {(3,9):1,(4,9):1,(7,9):-h}, f)

# Both the initial rows and W depend affinely on h. Comparing the
# constant and linear coefficients therefore suffices for every real h.
rows,W0 = evaluate(0)
rows1,W1 = evaluate(1)
assert rows == rows1 and W1-W0 == -J
assert gram(rows) == 576*(C(1)-P) and W0*P == C()
assert (J*P).star()*(J*P) == P
print('Initial dimension 4. Invariant dimension 4 at h=0, 0 otherwise.')
