"""Finite diagnostics for the quantitative planar proof, Python 3."""
from fractions import Fraction as F
from math import cos, exp, isclose, pi, sin, sqrt
from random import Random


def killed_coordinate(side):
    # Compare independently uniformized matrices with their sine expansion.
    P = [[float(i == j) for j in range(side)] for i in range(side)]
    t = float((side+1)**2)
    order = int(t + 20*sqrt(t) + 60)
    R = [[0.]*side for _ in range(side)]
    wt = exp(-t/2)
    for k in range(order+1):
        for i in range(side):
            for j in range(side):
                R[i][j] += wt*P[i][j]
        P = [[((row[j-1] if j else 0)+(row[j+1] if j+1 < side else 0))/2
              for j in range(side)] for row in P]
        wt *= t/(2*(k+1))
    angle = pi/(side+1)
    for x in range(1, side+1):
        for y in range(1, side+1):
            terms = [2*sin(j*x*angle)*sin(j*y*angle)/(side+1)
                     * exp(-t*(1-cos(j*angle))/2) for j in range(1, side+1)]
            assert isclose(sum(terms), R[x-1][y-1], rel_tol=1e-10)
            assert abs(sum(terms[1:])) < terms[0]/2


def flow_check(n):
    rng = Random(n)
    vertices = list(range(n*n))
    h = [F(min(i+1, n-i, j+1, n-j)) for i in range(n) for j in range(n)]

    def nbrs(i):
        return [j for j in vertices if abs(i//n-j//n)+abs(i%n-j%n) == 1]

    adj = [nbrs(i) for i in vertices]
    g = [sum(h[j] for j in adj[i])/4 for i in vertices]
    z = sum(x*y for x, y in zip(h, g))
    stationary = [x*y/z for x, y in zip(h, g)]
    counts = [0 for i in vertices]
    residual = [F(0) for i in vertices]
    eta = [1 for i in vertices]
    for _ in range(250):
        i = rng.choice([j for j in vertices if eta[j]])
        j = rng.choice(adj[i])
        eta[i] -= 1
        eta[j] += 1
        counts[i] += 1
        for k in adj[i]:
            residual[k] += int(k == j)-h[k]/(4*g[i])
        f = [j/p for j, p in zip(counts, stationary)]
        for x in vertices:
            lap_f = sum(h[x]*h[y]*(f[x]-f[y])/(4*z) for y in adj[x])
            assert lap_f == 1-eta[x]+residual[x]


if __name__ == "__main__":
    for length in range(2, 15):
        killed_coordinate(length)
    print("Sine kernel agrees with Poissonized walk for sides 2 to 14")
    for length in (2, 3, 5):
        flow_check(length)
    print("Exact cumulative flow checked after 750 individual transitions")
