"""Finite diagnostics for the planar argument. Python 3 standard library."""
from fractions import Fraction as F
from itertools import product
from math import isclose, log


def inverse(matrix):
    size = len(matrix)
    a = [row[:] + [F(i == j) for j in range(size)]
         for i, row in enumerate(matrix)]
    for col in range(size):
        pivot = next(i for i in range(col, size) if a[i][col])
        a[col], a[pivot] = a[pivot], a[col]
        a[col] = [v/a[col][col] for v in a[col]]
        for i in range(size):
            if i != col and a[i][col]:
                a[i] = [v-a[i][col]*w for v, w in zip(a[i], a[col])]
    return [row[size:] for row in a]


def small_network(n):
    points = list(product(range(n), repeat=2))
    N = n*n
    # Rational pyramid in place of the log, to test the general matrix identities.
    h = [F(min(i+1, n-i, j+1, n-j)) for i, j in points]
    edges = [(i, j) for i, (x, y) in enumerate(points)
             for j, (u, v) in enumerate(points) if abs(x-u)+abs(y-v) == 1]
    g = [sum(h[j] for i, j in edges if i == x)/4 for x in range(N)]
    z = sum(x*y for x, y in zip(h, g))
    pi = [x*y/z for x, y in zip(h, g)]
    q = {(i, j): h[j]/(4*g[i]) for i, j in edges}
    lap = [[pi[i]*(int(i == j)-q.get((i, j), 0)) for j in range(N)] for i in range(N)]
    shift = F(1, N)
    inv = inverse([[v+shift for v in row] for row in lap])
    G = [[v-shift for v in row] for row in inv]
    for i, j in product(range(N), repeat=2):
        assert G[i][j] == G[j][i]
        assert sum(lap[i][l]*G[l][j] for l in range(N)) == int(i == j)-shift
    total = sum(pi[i]*q[i, j]*(G[i][i]+G[j][j]-2*G[i][j])/2 for i, j in edges)
    assert total == N-1

    def energy(eta):
        return sum(eta[i]*G[i][j]*eta[j] for i, j in product(range(N), repeat=2))/2

    checked = 0
    for start in range(N):
        state = [(j+start) % 4 - 1 for j in range(N)]  # -1 is asleep
        eta = list(map(abs, state))
        active = [max(0, v) for v in state]
        m = F(sum(eta), N)
        e = energy(eta)
        drift = correction = F(0)
        for i, j in edges:
            if active[i]:
                new = eta[:]
                new[i] -= 1
                new[j] += 1
                rate = q[i, j]*active[i]
                drift += rate*(energy(new)-e)
                correction += rate*(G[i][i]+G[j][j]-2*G[i][j])/2
        assert drift == sum(x*(m-x)/p for x, p in zip(active, pi))+correction
        checked += 1
    print("Side", n, "projection and trace exact, generator checks:", checked)


def log_network(half, b):
    # For n=2*half-1, shell j is at max distance j from the centre.
    h = [1.0] + [min(1.0, log(half/j)/b) for j in range(1, half+1)]
    energy = sum((2*j-1)*(h[j-1]-h[j])**2 for j in range(1, half+1))
    if half <= 50:
        def height(i, j):
            return h[max(abs(i), abs(j))]

        sites = list(product(range(1-half, half), repeat=2))
        entropy = entropy2 = direct = 0.
        for i, j in sites:
            x = height(i, j)
            nbrs = [height(i+u, j+v) for u, v in ((1, 0), (-1, 0), (0, 1), (0, -1))]
            g = sum(nbrs)/4
            direct += x*(x-g)
            entropy += sum(x*y/4*log(y/g) for y in nbrs if y)
            entropy2 += x*g*log(x/g)
        assert isclose(direct, energy, rel_tol=1e-10)
        assert isclose(entropy, entropy2, rel_tol=1e-10)
        assert 0 <= entropy <= energy+1e-12
    return energy


if __name__ == "__main__":
    for side in range(2, 5):
        small_network(side)
    for parameter in (2, 4, 6):
        vals = [log_network(half, parameter) for half in (40, 1000, 100000)]
        assert isclose(vals[-1], 2/parameter, rel_tol=0.005)
        print("b =", parameter, "energies:", *(f"{v:.6f}" for v in vals),
              "limit:", f"{2/parameter:.6f}")
