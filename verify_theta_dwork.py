"""Independent exact Lagrange-inversion check of the theta congruence.
Standard library; use assertions (do not run with -O).
"""
from fractions import Fraction as Q
from math import comb


def mod(a, p):
    a = Q(a)
    assert a.denominator % p
    return a.numerator * pow(a.denominator, -1, p) % p


def theta_log(p):
    # f''=sl^2, sl is the inverse of a*H(a^4).
    N = (p*p+3)//4
    H = [Q(comb(2*j, j), 4**j*(4*j+1)) for j in range(N)]
    f = [Q(0)]
    for k in range(1, N+1):
        n, e = 4*k-2, -(4*k-2)
        b = [Q(1)]
        # H*(H**e)' = e*H'*(H**e)
        for j in range(1, k):
            b.append(sum(((e+1)*i-j)*H[i]*b[j-i]
                         for i in range(1, j+1))/j)
        f.append(2*b[-1]/(n*(n+1)*(n+2)))
    return f


def exp_series(g):
    w = [Q(1)]
    for j in range(1, len(g)):
        w.append(sum(k*g[k]*w[j-k] for k in range(1, j+1))/j)
    return w


def check(p):
    f = theta_log(p)
    N = len(f)-1
    m = (p-3)//4
    H = mod(Q(comb(2*m, m), 4**m), p)
    for k in range(1, N):
        expected = H if 4*k == p+1 else 0
        if k % p == 0:
            expected += mod(f[k//p], p)
        assert mod(p*f[k], p) == expected % p, (p, k)
    assert mod(p*f[p], p) == pow(12, -1, p)
    assert mod(p*f[N], p) == pow(3, -1, p)
    g = f.copy()
    g[(p+1)//4] = Q(0)
    W = exp_series(g)
    assert all(w.denominator % p for w in W[:-1])
    assert mod(p*W[-1], p) == pow(3, -1, p)
    g[p] = Q(0)
    broken = exp_series(g[:p+1])
    assert all(w.denominator % p for w in broken[:-1])
    assert mod(p*broken[-1], p) == -pow(12, -1, p) % p
    print(p, N-1, 'coefficient congruences; exact boundary and deletion controls OK')


if __name__ == '__main__':
    for p in (7, 11, 19):
        check(p)
