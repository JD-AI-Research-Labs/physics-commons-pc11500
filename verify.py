# SPDX-License-Identifier: Apache-2.0
"""Finite diagnostics of the weighted estimate. No simulation of tail laws."""
from fractions import Fraction as F
from math import log, pi, sqrt


def tent(n):
    w = lambda x: max(F(0), 1 - F(abs(x), n))
    sites = range(-n, n + 1)
    w_sum = sum(w(i) for i in sites)
    square = sum(w(i)**2 for i in sites)
    cost = n * sum(max(0, w(i) - (w(i - 1) + w(i + 1)) / 2)
                   for i in sites)
    assert w_sum == n and square == F(2*n*n + 1, 3*n) and cost == 1


def disk(n, a):
    """Finite lattice sum. Outside the open disk the positive part is zero."""
    scale = n*n
    values = [max(0.0, log((1 + a*a) / (a*a + k/scale)) / 2)
              for k in range(scale + 1)]

    def at(x, y):
        s = x*x + y*y
        return values[s] if s < scale else 0.0

    mass = square = cost = 0.0
    for i in range(-n + 1, n):
        for j in range(-n + 1, n):
            value = at(i, j)
            if value:
                mass += value
                square += value * value
                nbr = at(i+1, j) + at(i-1, j) + at(i, j+1) + at(i, j-1)
                cost += max(0.0, value - nbr / 4)
    return mass/scale, square/scale, cost


def continuous(a):
    # Squared radius is uniform on [0,1] under normalized disc area.
    u = a*a
    l = log((1 + u)/u)
    return pi*(1-u*l)/2, pi*(2-u*(l*l+2*l))/4, pi/(2*(1+u))


def coefficient(d, w, v, cost):
    # Dimensionless, dividing out B(rho)^(d/2)/rho in (9).
    alpha = 4*w/((4-d)*v)
    excess = alpha*v-w
    direct = alpha*alpha*v/2*(cost/excess)**(d/2)
    assert excess > 0
    return direct


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    checks = 0
    for rate in map(F, ["1/100", "1/8", "1/4", "1/3", "2/5", "1", "5"]):
        def score(j):
            return j * (1 - rate * (j - 2))
        centre = int(1 + 1 / (2 * rate))
        bound = max(score(j) for j in (2, max(2, centre), centre + 1))
        assert bound == max(map(score, range(2, 201)))
        if rate >= F(1, 3):
            assert bound == 2
        for j in range(201):
            assert int(j == 1) == 2*j - j*j + j*max(j-2, 0)
            for h in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
                assert j*h - rate*j*max(j-2, 0) <= bound*h
                checks += 1
    print("Exact sleep balance tests:", checks)
    for n in range(1, 40):
        tent(n)
    one = coefficient(1, 1, 2/3, 1)
    assert abs(one - 4/sqrt(3)) < 1e-12
    print("Tent, 39 exact lattice tests, coefficient", f"{one:.8f}")
    print("Disk, a = 0.25, L, W, V, D")
    limits = continuous(.25)
    for n in [32, 64, 128, 256]:
        row = disk(n, .25)
        print(n, *(f"{x:.7f}" for x in row))
    print("limit", *(f"{x:.7f}" for x in limits))
    assert max(abs(x-y) for x, y in zip(row, limits)) < .01
    print("Geometric coefficient on the disk")
    for a in [.25, .1, .01, .001]:
        v = coefficient(2, *continuous(a))
        print(a, f"{v:.8f}")
        assert v >= pi
    assert v - pi < .001
