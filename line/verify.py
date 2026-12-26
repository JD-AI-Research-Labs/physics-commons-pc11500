"""Independent finite checks of the uniform centring and Poisson tilting formulas."""
from fractions import Fraction as F
from itertools import product
from math import exp, isclose, log


def check_energy(n):
    h = [min(i+1, n-i) for i in range(n)]
    g = [x - (i == n//2) for i, x in enumerate(h)]
    z = sum(x*y for x, y in zip(h, g))
    pi = [F(x*y, z) for x, y in zip(h, g)]
    flow = [F(x*y, 2*z) for x, y in zip(h, h[1:])]
    logs = [log(x/h[n//2]) for x in h]
    grad = sum(float(c)*(x-y)**2 for c, x, y in zip(flow, logs, logs[1:]))

    def energy(eta):
        mean = F(sum(eta), n)
        val = b = F(0)
        for i, c in enumerate(flow):
            b += eta[i]-mean
            val += b*b/(2*c)
        return val

    count = 0
    for state in product((-1, 0, 1, 2), repeat=n):
        eta = list(map(abs, state))
        x = [max(j, 0) for j in state]
        m = F(sum(eta), n)
        v = energy(eta)
        value = sum(float(y-m)*ell for y, ell in zip(eta, logs))
        assert value*value <= 2*float(v)*grad + 1e-12
        drift = F(0)
        for i, a in enumerate(x):
            if a:
                for j in (i-1, i+1):
                    if 0 <= j < n:
                        nxt = eta[:]
                        nxt[i] -= 1
                        nxt[j] += 1
                        drift += a*F(h[j], 2*g[i])*(energy(nxt)-v)
        f = [a/p for a, p in zip(x, pi)]
        formula = (1+m)*sum(f)-sum(a*b for a, b in zip(x, f))-(f[0]+f[-1])/2
        assert drift == formula
        count += 1
    print("Uniform energy identity and endpoint inequality:", n, "sites,", count, "states")

    for k in (1, 2, 3):
        av = sum(energy([placement.count(i) for i in range(n)])
                 for placement in product(range(n), repeat=k))/n**k
        theory = sum(F(k*i*(n-i), n*n)/(2*c) for i, c in enumerate(flow, 1))
        assert av == theory
    print("Binomial initial energy:", n, "sites, k = 1 to 3")


def check_tilt():
    count = 0
    for c in (0.01, 0.1, 1):
        for v in (1, 3, 10):
            for t in (1, 100, 1000):
                k = (2*c*t/v)**(1/3)
                assert isclose(v*k+c*t/k**2, 3*(c/4)**(1/3)*v**(2/3)*t**(1/3))
                count += 1
    for u in (3, 4, 8):
        for eps in (0.2, 0.5):
            for length in (4, 10):
                rate = exp(-u)*length
                q = exp((1-eps)*u + 0.25)
                term = total = exp(-rate)
                for k in range(1, 100):
                    term *= rate*q/k
                    total += term
                assert isclose(total, exp(length*exp(0.25-eps*u)-rate), rel_tol=1e-13)
                count += 1
    print("Scalar minimization and Poisson tilt:", count, "cases")


if __name__ == "__main__":
    for n in (3, 5):
        check_energy(n)
    check_tilt()
