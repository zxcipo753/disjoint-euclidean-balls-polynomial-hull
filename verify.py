#!/usr/bin/env python3
"""Exact checks for Disjoint Euclidean balls whose polynomial hull gains interior.

These tests use the Python standard library. They check algebraic identities
and the constants in the uniform estimates. The analytic and geometric
arguments are in main.tex. No list of balls or Fourier modes is generated.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product

if not __debug__:
    raise RuntimeError("Run without -O so that every check is executed.")

# Constants as in the paper. The Fourier cutoff is d, distinct from the ball count.
tau, d = Q(1, 2**26), 2**60
L, B = 2*d, 2**448
delta, s = Q(1, 2**480), Q(1, 2**1024)
M, A0 = 2**20, 64
half = Q(1, 2)


def basis(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def add(v, w):
    return tuple(a+b for a, b in zip(v, w))


def sub(v, w):
    return tuple(a-b for a, b in zip(v, w))


def dot(v, w):
    return sum(a*b for a, b in zip(v, w))


def quadratic_tests(n):
    """Determining set for homogeneous quadratics, by polarization."""
    units = basis(n)
    yield from units
    for v, w in combinations_with_replacement(units, 2):
        if v != w:
            yield add(v, w)


def J(v):
    return tuple(t for x, y in zip(v[::2], v[1::2]) for t in (-y, x))


def check_complex_lines():
    # For p(z+te) = a + bt + ct^2 + ..., compare t real and t imaginary.
    # Both sides are homogeneous quadratics in the six real coefficients.
    for coeff in quadratic_tests(6):
        a, b, c = coeff[:2], coeff[2:4], coeff[4:]
        real_second = 2*dot(b, b) + 4*dot(a, c)
        imag_second = 2*dot(J(b), J(b)) - 4*dot(a, c)
        assert real_second + imag_second == 4*dot(b, b)

    # Columns (e,Je,Ja,a) in the proof. Check Gram = |a|^2 I identically.
    for a in quadratic_tests(4):
        e = (-a[2], a[3], a[0], -a[1])
        cols = [e, J(e), J(a), a]
        for i, j in product(range(4), repeat=2):
            assert dot(cols[i], cols[j]) == (i == j)*dot(a, a)

    # The tangent trace is full trace minus the two normal terms.
    # Test the normal difference formula on a spanning set of quadratic forms.
    for u in quadratic_tests(8):
        v, w = u[:4], u[4:]
        for i, j in combinations_with_replacement(range(4), 2):
            def bil(a, b):
                return a[i]*b[j] + a[j]*b[i]
            lhs = bil(v, v) + bil(J(v), J(v)) - bil(w, w) - bil(J(w), J(w))
            rhs = bil(sub(v, w), add(v, w)) + bil(J(sub(v, w)), J(add(v, w)))
            assert lhs == rhs
    print("PASS  Complex-line trace, chart frame and normal difference identities")


def check_periodic():
    # The two linear maps are inverses. The second sends Z^3 to the sheared lattice.
    def shear(u):
        x, y, t = u
        return x, y, t-Q(x, L)

    def lift(u):
        k, l, j = u
        return k, l, j+Q(k, L)

    for v in basis(3):
        assert shear(lift(v)) == lift(shear(v)) == v
        for w in basis(3):
            a, b, c = w
            assert dot(w, shear(v)) == dot((a-Q(c, L), b, c), v)

    # Frequency numerator after multiplication by L^2. This identity is
    # homogeneous quadratic. Its lower bound for a nonzero triple follows
    # by cases: b != 0, or a != 0 with |c| <= d, or only c != 0.
    for a, b, c in quadratic_tests(3):
        h2 = (a-Q(c, L))**2 + b*b
        assert L*L*h2 == (L*a-c)**2 + (L*b)**2
    assert d > 0 and min(L**2, (L-d)**2, 1) >= 1 and L > d
    assert (d+Q(d, L))**2 + 2*d*d <= (4*d)**2

    # Central binomial coefficient is maximal. Successive nonnegative-index
    # ratios (d-j)/(d+j+1), j = 0,...,d-1, lie between these endpoints.
    assert 0 < Q(1, 2*d) <= Q(d, d+1) < 1
    mass = (2*d+1)**3
    assert mass < 2**186 and mass*L**2*(4*d)**2 < 2**432 < B
    # Multipliers for orders 0,1,2 after dropping (2 pi)^(order-2) <= 1.
    for order in range(3):
        assert mass * L**2 * (4*d)**order < B

    # When the three distances to integers are <= tau, the squared
    # error after lifting is bounded by the next left hand side.
    assert 2*tau**2 + (tau+tau/L)**2 < (3*tau)**2
    # Otherwise one factor decays. Use Bernoulli on a block of m terms.
    m = 2**50
    x = 4*tau*tau
    assert 0 < tau < half and x*m == 1 and (1-x)*(1+x) <= 1
    assert 1+m*x == 2 and d == 1024*m
    assert mass * Q(1, 2**(d//m)) < half
    print("PASS  Shear, horizontal frequency gap, multiplier bounds and spike decay")


def check_boundary():
    assert 0 < tau*s < s < delta < half
    # For f(r)=(1-r)^3 with r=|v|^2, verify f', f'' and gluing at r=1.
    f = [1, -3, 3, -1]
    df = [i*f[i] for i in range(1, len(f))]
    ddf = [i*df[i] for i in range(1, len(df))]
    assert df == [-3, 6, -3] and ddf == [6, -6]
    assert sum(f) == sum(df) == sum(ddf) == 0
    # Df = 2 f' v, D^2 f = 2 f' I + 4 f'' v v^T.
    assert 2*3/(4*delta) <= 2/delta
    assert (2*3+4*6)/(4*delta)**2 <= 2/delta**2

    # Chart count, coordinate rounding, positive lower bound for cutoff sum.
    assert (2*4+1)**4 < M
    assert 4*(delta/2)**2 <= delta**2
    cutoff_min = Q(27, 64)
    assert (1-delta**2/(4*delta)**2)**3 == Q(15, 16)**3 > cutoff_min

    U = A0*M*B
    assert U == 2**474 and s/delta == Q(1, 2**544)
    height = U*s**2
    gradient = U*(s+2*s**2/delta)
    hess_error = U*(2*s*(2/delta) + s**2*(2/delta**2))
    assert height <= tau*s and half**2+height < 1
    assert gradient <= delta and hess_error < 1
    assert 2*(1-delta)-gradient > 0  # radial derivative throughout the shell
    assert 2*(1-tau*s)-gradient > 0  # regular zero level
    normal_gap = tau*s + gradient
    assert normal_gap <= 2*delta
    frozen_gap = 4*delta + 2*delta + normal_gap
    assert frozen_gap <= 8*delta
    # Two normal rank-one terms, each with difference <= 2 B |nu-a|.
    assert 4*B*frozen_gap <= 32*delta*B == Q(1, 2**27)
    lower = A0*cutoff_min*(half-32*delta*B)-2
    assert 4-lower == -Q(1006632933, 134217728) < 0
    print("PASS  Cutoffs, height, gradient and full Hessian remainder")
    print("PASS  Upper bound for the tangential trace away from the patches:", 4-lower)


def check_cover():
    # The projected coordinates and the positive branch of the spherical lift.
    assert 6*delta+3*tau*s <= 7*delta < 1
    assert 7*delta+(7*delta)**2 <= 8*delta
    assert 8*delta+2*delta == 10*delta
    assert (1-6*delta)+(1-(7*delta)**2) > 1
    error = tau*s + (6*delta+7*delta)*(3*tau*s)
    assert error == (1+39*delta)*tau*s < 2*tau*s
    R = 8*tau*s
    assert 3*tau*s + error < 5*tau*s < R
    assert tau*s == Q(1, 2**1050)
    assert 5*tau*s + tau*s < R    # slack for the additional coordinates

    # Weighted center offsets after clearing r1+r2. Bilinear identities
    # in radii and one spatial coordinate, checked on basis vectors.
    for (r1, r2), (b1, b2) in product(basis(2), repeat=2):
        num = r1*b1+r2*b2
        assert num-(r1+r2)*b1 == r2*(b2-b1)
        assert num-(r1+r2)*b2 == r1*(b1-b2)

    # First oversized list, separation within one chart and lattice count.
    assert 4*M*R == s/2 < s
    assert 10*delta+s <= 11*delta
    assert (2*11+1)**4 == 279841 < M
    assert 2*M*R == s/4 and 1-2*M*R > half
    print("PASS  Spherical lift, coverage, merge containment and list bound")
    print("PASS  Exclusion of the half-radius ball and positive slice margin")

    # The product contains the ball of radius tau*s. The unscaled slab
    # excludes points with extra-coordinate norm 1/4. Check the common
    # dilation of centers AND radii, including preservation of the gap.
    assert M*R == s/8 == Q(1, 2**1027) < Q(1, 4)
    D = 1/(2*tau*s)
    assert D == 2**1049 and D*tau*s == half
    assert D > 1 and D*(1-2*M*R) == D*(1-s/4) > half
    print("PASS  Slab radius s/8 and dilation 2^1049 to the closed half-ball")


if __name__ == "__main__":
    check_complex_lines()
    check_periodic()
    check_boundary()
    check_cover()
    print("All exact finite checks passed. See main.tex for the proof.")
