"""Exact checks of the examples, separate from the universal certificate.

Run python3 examples.py with Python 3.10+ and assertions enabled.
Only the standard library is used. All spherical means have total mass one.
"""
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod

if not __debug__:
    raise SystemExit("Enable assertions to run these checks.")


def triples(limit):
    for i in range(limit + 1):
        for j in range(limit + 1 - i):
            for k in range(limit + 1 - i - j):
                yield i, j, k


# Meridians. Coefficients of polynomials in z start at z^0.
# These are 16 times the Legendre polynomials P_6 and P_7.
LEG = {6: [-5, 0, 105, 0, -315, 0, 231],
       7: [0, -35, 0, 315, 0, -693, 0, 429]}


def integral(p):
    return sum(F(c, j + 1) for j, c in enumerate(p) if j % 2 == 0)


def gauss(p, n):
    # The remainder agrees with p at all n Gaussian heights. Its degree
    # is below n, so integrating it gives the Gaussian sum even for large p.
    r = p.copy()
    while len(r) > n:
        lead = F(r[-1], LEG[n][-1])
        for j, coeff in enumerate(reversed(LEG[n])):
            r[-1 - j] -= lead * coeff
        r.pop()
    return integral(r)


def error(a, b, c, n, moved):
    # Basis (x+iy)^a (x-iy)^b z^c. The azimuthal frequency is h.
    # Both 12-point rings integrate nonmultiples of 12 to zero.
    h = a - b
    if h % 12:
        return 0
    m = (a + b) // 2
    p = [0] * (2*m + c + 1)             # z^c (1-z^2)^m
    for k in range(m + 1):
        p[2*k + c] = (-1)**k * comb(m, k)
    phase = (-1)**(abs(h) // 12)         # rotation by pi/12
    value = gauss(p, n) + moved * (phase - 1) * p[0]
    return value - (integral(p) if h == 0 else 0)


def meridians():
    moved = F(512, 3003)
    # At z=0 integrate the cardinal polynomial P_7(z)/(z P_7'(0)).
    central = integral([F(v, LEG[7][1]) for v in LEG[7][1:]])
    assert central == F(256, 1225) and 0 < moved < central
    for n, weight, count in [(6, 0, 364), (7, moved, 560)]:
        d = 2*n - 1
        terms = list(triples(d))
        assert len(terms) == count == comb(d + 3, 3)
        for a, b, c in terms:
            assert error(a, b, c, n, weight) == 0, (a, b, c)
        assert error(0, 0, 2*n, n, weight) != 0
        nodes = 12*n + (12 if weight else 0)
        print(f"{nodes} points, degree {d}: {count} monomials passed, z^{2*n} fails")
    assert error(12, 0, 0, 7, 0) == 2*moved
    assert error(12, 0, 0, 7, moved/2) == moved
    print("Unshifted and half-transfer controls fail at frequency 12")


# X=x^2, Y=y^2, Z=z^2. The input to mean is a tuple of exponents of X,Y,Z.
def mean(e):
    def odd(k):
        return prod(range(1, 2*k, 2))
    return F(prod(map(odd, e)), odd(sum(e) + 1))


def qprod(d, factors):
    # Each pair (a,b) denotes a + b sqrt(d).
    x, y = 1, 0
    for a, b in factors:
        x, y = x*a + d*y*b, x*b + y*a
    return x, y


def grids():
    # McLaren Table 2 and Lebedev 11.1. Squared coordinates and
    # per-point weights, with the signs counted by multiplicity.
    rows = [((1, 0, 0), F(4, 315)), ((1, 1, 1), F(27, 1280)),
            ((1, 1, 0), F(64, 2835)), ((9, 1, 1), F(14641, 725760))]
    grid = []
    for seed, w in rows:
        for p in sorted(set(permutations(seed))):
            assert len(set(p)) <= 2       # two equal squared coordinates
            grid.append(([F(x, sum(p)) for x in p], w, 2**sum(x != 0 for x in p)))
    assert sum(n for p, w, n in grid) == 50

    def mclaren(e):
        return sum(w*n*prod(x**k for x, k in zip(p, e)) for p, w, n in grid)

    # Bellet, Brachet and Croisille, Table 1, N=3. Besides the eight
    # (1/3,1/3,1/3) points there are two conjugate 24-point orbits.
    # One has squared coordinates (r,r,1-2r), r=1/(2+(2-sqrt(3))^2).
    # Summing a quantity and its conjugate gives twice its rational part.
    def bellet(e):
        r = (F(9, 33), F(4, 33))
        s = (1 - 2*r[0], -2*r[1])
        w = (F(61, 3360), F(-3, 2240))
        total = 8 * F(9, 560) * F(1, 3)**sum(e)
        for k in e:                      # each possible position of s
            factors = [w] + [r]*(sum(e)-k) + [s]*k
            total += 8 * 2 * qprod(3, factors)[0]
        return total

    # Both grids have all independent signs, so any odd exponent cancels.
    for name, rule, delta in [("McLaren 50", mclaren, F(-8, 135135)),
                              ("Bellet et al. 56", bellet, F(-128, 405405))]:
        terms = list(triples(5))
        assert len(terms) == 56
        for e in terms:
            assert rule(e) == mean(e), (name, e)
        assert rule((0, 0, 6)) - F(1, 13) == delta
        print(f"{name}: 56 even moments passed, z^12 error {delta}")


def popov():
    # Popov (2008), formula (7). u = 1+5(AX-BY)(AY-BZ)(AZ-BX)
    # with A=(sqrt(5)+1)/2 and B=(sqrt(5)-1)/2.
    A, minus_B = (F(1, 2), F(1, 2)), (F(1, 2), F(-1, 2))
    terms = [((1, 0), ())]
    for bits in product((0, 1), repeat=3):
        indices = tuple((j + bit) % 3 for j, bit in enumerate(bits))
        factors = [(5, 0)] + [(A, minus_B)[bit] for bit in bits]
        terms.append((qprod(5, factors), indices))

    # Two normal axes lie in each coordinate plane. Check one point per
    # circle and its pole using squared coordinates. Signs do not affect u.
    # On the circles AX=BY, so u=1 identically. The pole has X:Y=A:B.
    hi, lo = (F(1, 2), F(1, 10)), (F(1, 2), F(-1, 10))
    for x, y, target in [(hi, lo, 0), (lo, hi, 1)]:
        p = [x, y, (0, 0)]
        for _ in range(3):
            values = [qprod(5, [w] + [p[j] for j in ids]) for w, ids in terms]
            assert tuple(map(sum, zip(*values))) == (target, 0)
            p = p[1:] + p[:1]

    def moment(k):
        a, b = 0, 0
        for group in product(terms, repeat=k):
            coeffs, indices = zip(*group)
            ids = sum(indices, ())
            m = mean(tuple(ids.count(j) for j in range(3)))
            x, y = qprod(5, coeffs)
            a, b = a + x*m, b + y*m
        assert b == 0
        return a

    u, u2 = moment(1), moment(2)
    assert (u, u2, u-u2) == (F(16, 21), F(2048, 3003), F(80, 1001))
    print(f"Popov means of u, u^2 and u(1-u): {u}, {u2}, {u-u2}")


if __name__ == "__main__":
    meridians()
    grids()
    popov()
    print("PASS")
