"""Finite checks of Section 6. Run with Python 3.10+ and NumPy.

The numerical route uses dense matrix products and a full Hermitian
diagonalization, with no block decomposition of the probe. The analytic
predictions use the formulas in the text. No plotting or network access.
"""
from fractions import Fraction as F
from math import pi, sqrt
import numpy as np

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]],
                  [[1, 0], [0, -1]]], dtype=complex)


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def close(x, y, message):
    require(np.allclose(x, y, rtol=3e-11, atol=3e-11), message)


def sphere(n, N, radius):
    j = (n - 1) / 2
    m = np.arange(n) - j
    jp = np.diag(np.sqrt((j-m[:-1]) * (j+m[:-1]+1)), -1)
    x = np.zeros((3, N, N), complex)
    x[:, :n, :n] = (jp + jp.T) / 2, (jp - jp.T) / (2j), np.diag(m)
    return x * (radius / sqrt(j * (j+1)))


def comm(x):
    return np.array([(x[i] @ x[j] - x[j] @ x[i]) / 1j
                     for i, j in [(1, 2), (2, 0), (0, 1)]])


def observables(x):
    N = x.shape[-1]
    C = comm(x)
    # The sum of the three tests with linear position functions.
    return (N * sum(np.trace(c @ c) for c in C) / 2,
            2 * pi * sum(np.trace(u @ c) for u, c in zip(x, C)))


def index(x, y):
    N = x.shape[-1]
    Q = x - np.asarray(y)[:, None, None] * np.eye(N)
    D = sum(np.kron(s, u) for s, u in zip(PAULI, Q))
    H = np.kron(np.eye(2), sum(u @ u for u in Q))
    W = sum(np.kron(s, c) for s, c in zip(PAULI, comm(x)))
    close(D, D.conj().T, 'Hermiticity')
    close(D @ D, H - W, 'Pauli sign')
    eig = np.linalg.eigvalsh(D)
    # Skip singular points by construction. Fail rather than silently
    # infer an index if the numerical gap is too small.
    require(np.min(np.abs(eig)) > 1e-9, 'unresolved probe eigenvalue')
    return int(np.count_nonzero(eig > 0)) - N


def run():
    rng = np.random.default_rng(5271)
    cases = samples = exact = pairs = 0
    wrong_energy = wrong_charge = 0
    for n in [2, 3, 4, 7, 16, 17, 32]:
        j = F(n-1, 2)
        for k in range(n-1):
            m = k-j
            require((2*m+1)**2 < 4*j*(j+1), 'determinant discriminant')
            exact += 1
        for N in (n, 2*n, 3*n+1):
            for R in (0.75, 1.25):
                x = sphere(n, N, R)
                xt = x.transpose(0, 2, 1)
                c = R/sqrt(float(j*(j+1)))
                boundary = c * float(j)
                V = 2*N*n*R**4/(n*n-1)
                T = 2*pi*c*n*R**2
                close(observables(x), (V, T), 'energy or current')
                close(observables(xt), (V, -T), 'transpose')
                if n != N:
                    wrong_energy += int(not np.isclose(V, observables(x)[0]*n/N))
                    wrong_charge += int(not np.isclose(T, observables(x)[1]*n/N))
                for factor in [0.19, 0.86, 1-1e-5, 1+1e-5, 1.4]:
                    u = rng.standard_normal(3)
                    y = factor*boundary*u/np.linalg.norm(u)
                    for matrices, sign in [(x, 1), (xt, -1)]:
                        require(index(matrices, y) == sign*int(factor < 1),
                                'sphere index at n=%d, N=%d' % (n, N))
                        samples += 1
                if N == 2*n:
                    pair = x.copy()
                    pair[:, n:, n:] = xt[:, :n, :n]
                    close(observables(pair), (2*V, 0), 'cancellation')
                    require(index(pair, [0, 0, boundary / 3]) == 0, 'paired index')
                    pairs += 1
                cases += 1
    require(wrong_energy == wrong_charge == 28, 'wrong scaling controls')
    print('PASS  determinant discriminants in rational arithmetic:', exact)
    print('PASS  rank, block and radius combinations:', cases)
    print('PASS  signed full-matrix probe tests:', samples)
    print('PASS  opposing sphere pairs:', pairs)
    print('PASS  wrong energy rank factor rejected:', wrong_energy)
    print('PASS  wrongly normalized current rejected:', wrong_charge)
    print('Finite checks of Section 6 only.')


if __name__ == '__main__':
    run()
