#!/usr/bin/env python3
"""Exact checks and a single-index center generator for Theorem 10 in main.tex.

Use Python 3.8 or later with assertions enabled. No network or local files.
The proof for arbitrary separation in Theorem 9 is analytic.
"""
import os
import sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

os.environ["OMP_NUM_THREADS"] = "1"
if not __debug__:
    raise SystemExit("Run without -O. The checks require assertions.")

TAU = Q(1, 2**26)
D = 2**60                         # Fourier degree d
L = 2*D
B = 2**448
Z = 2**1024                       # reciprocal chart spacing
DELTA = Q(1, Z)
S = Q(1, 2**1536)
R = 8*TAU*S
BLOCK = 32
H, T = 1024, 16
PERIOD = 2**512                   # s/delta^2
UNIT = PERIOD//(H*T)              # one offset step in numerator units
ZERO = (0, 0, 0, 0)
BASIS = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))


def add(u, v):
    return tuple(a+b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a-b for a, b in zip(u, v))


def mul(c, u):
    return tuple(c*x for x in u)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def norm2(u):
    return dot(u, u)


def turn(u):
    x, y, z, w = u
    return -y, x, -w, z


def frame_e(u):
    x, y, z, w = u
    return -z, w, x, -y


def bracket(u, v):
    x, y, z, w = u
    a, b, c, d = v
    return x*c-y*d-z*a+w*b, x*d+y*c-z*b-w*a


def nearest(x):
    return (x+Q(1, 2))//1


def parity(p):
    return tuple(x % 2 for x in p)


# Each predecessor step decreases the four-bit lexicographic color.
STEPS = tuple(product((-1, 0, 1), repeat=4))
COLORS = tuple(product((0, 1), repeat=4))
EARLIER = {c: tuple(h for h in STEPS if parity(add(c, h)) < c) for c in COLORS}


@lru_cache(maxsize=16384)
def offset(p):
    """Return (u,v) representing beta_p = (u+iv)/(HT)."""
    blocked = set()
    for h in EARLIER[parity(p)]:
        a, b = offset(add(p, h))
        # [p,p+h] = [p,h]. The translation numerator is 32^2 [p,h].
        x, y = bracket(p, h)
        blocked.add(((a+(H*x+UNIT//2)//UNIT) % T,
                     (b+(H*y+UNIT//2)//UNIT) % T))
    return next(pair for pair in product(range(T), repeat=2)
                if pair not in blocked)


def phase_num(m):
    """Horizontal phase in [0,1)^2 with common denominator PERIOD."""
    p = tuple(i//BLOCK for i in m)
    anchor = mul(BLOCK, p)
    r = sub(m, anchor)
    code = (r[0]+BLOCK*r[1], r[2]+BLOCK*r[3])
    # [m,anchor]=[r,anchor], avoiding unnecessarily large intermediate terms.
    gauge = bracket(r, anchor)
    return tuple((x+(PERIOD//H)*u+UNIT*v) % PERIOD
                 for x, u, v in zip(gauge, code, offset(p)))


def coordinates(m, k, ell, j):
    if len(m) != 4 or not (Z-2)**2 <= norm2(m) <= (Z+2)**2:
        raise ValueError("chart outside W")
    ph = tuple(Q(n, PERIOD) for n in phase_num(m))
    q = (k+ph[0], ell+ph[1], j+Q(k, L))
    if norm2(q)*S*S > (7*DELTA)**2:
        raise ValueError("triple outside the retained cap")
    return ph, q


def rational_lift(m, q):
    w = mul(DELTA, m)
    e = frame_e(w)
    tangent = add(add(mul(q[0], e), mul(q[1], turn(e))), mul(q[2], turn(w)))
    return add(mul((3-norm2(w))/2, w), mul(S, tangent))


def center_eighths(m, k, ell, j):
    """Return integers 8*c for the rational unit-ball family in Section 9."""
    _, q = coordinates(m, k, ell, j)
    b0 = rational_lift(m, q)
    return tuple(nearest(8*x/R) for x in b0)


def test_initial_failure():
    for a, b in ((480, 1024), (1024, 1536)):
        delta, s = Q(1, 2**a), Q(1, 2**b)
        k, j = -delta/s, delta/(s*L)
        assert k.denominator == j.denominator == 1 and j+k/L == 0
        assert (1-2*delta)**2 < 1+delta**2 < (1+2*delta)**2
        assert abs(s*k) == delta < 7*delta
        assert 0 < 2*delta**6 < (16*TAU*s)**2
    assert Q(1, 2**480)**2 * 2**1024 == 2**64
    print("Zero phase: distinct intersecting lifts at both scales.")


def test_identities():
    # Degree-two identities in one real vector use the basis and pair sums.
    for a in BASIS + tuple(add(u, v) for u in BASIS for v in BASIS):
        f = frame_e(a)
        rows = (f, turn(f), turn(a), a)
        assert all(dot(u, v) == (i == j)*norm2(a)
                   for i, u in enumerate(rows) for j, v in enumerate(rows))
        assert bracket(a, a) == (0, 0)
        assert turn(turn(a)) == mul(-1, a)
    for x, y in product(BASIS, repeat=2):
        assert bracket(x, y) == (dot(frame_e(x), y), dot(turn(frame_e(x)), y))
        assert bracket(x, y) == mul(-1, bracket(y, x))
    # The two determinant identities in Lemma 11 are quadratic in four vectors.
    # Check the basis and all pair sums in the direct sum by polarization.
    def residuals(v):
        w, b, x, y = (v[4*i:4*i+4] for i in range(4))
        assert sub(sub(bracket(w, b), bracket(w, x)), bracket(x, b)) == \
            bracket(sub(w, x), sub(b, x))
        # Here w plays the role of the second lift b'.
        assert sub(sub(bracket(x, b), bracket(y, w)), bracket(x, y)) == \
            add(bracket(x, sub(b, w)), bracket(sub(x, y), sub(w, y)))
    basis16 = [tuple(int(i == j) for i in range(16)) for j in range(16)]
    for a in basis16:
        residuals(a)
        for b in basis16:
            residuals(add(a, b))
    print("Frame, determinant and cross-chart identities: exact polarization checks passed.")


def test_local_rule():
    assert BLOCK**2 == H and PERIOD == S/DELTA**2 and UNIT*H*T == PERIOD
    assert 3**4-1 < T*T
    # The offset grid is cyclic in both coordinates. Relative to the selected
    # nearest cell the target lies in [-1/2,1/2]^2, including ties.
    def gap(j):
        return max(0, 2*min(j, T-j)-1)  # twice distance to closed rounding cell
    assert min(gap(i)**2+gap(j)**2 for i, j in product(range(T), repeat=2)
               if (i, j) != (0, 0)) == 1
    assert sorted(a+BLOCK*b for a, b in product(range(BLOCK), repeat=2)) == list(range(H))
    for a in range(BLOCK):
        for h in range(-21, 22):
            assert abs((a+h)//BLOCK) <= 1
    for c in COLORS:
        for h in STEPS:
            other = parity(add(c, h))
            assert (other == c) == (h == ZERO)
            assert (h in EARLIER[c]) == (other < c)
    assert sum(map(len, EARLIER.values())) == 16*80//2
    # For each color, compute the complete set of predecessor displacements.
    # A child with displacement h can reach h + each of its own displacements.
    reachable = {}
    for c in COLORS:
        points = {ZERO}
        for h in EARLIER[c]:
            child = parity(add(c, h))
            points.update(add(h, z) for z in reachable[child])
        reachable[c] = points
    assert tuple(len(reachable[c]) for c in COLORS) == (
        1, 3, 11, 17, 75, 97, 169, 203, 971, 1121, 1593, 1787, 3305, 3643, 4691, 5097)
    assert max(map(len, reachable.values())) == 5097
    assert all(max(map(abs, z)) <= 15 for points in reachable.values() for z in points)
    print("A single chart phase requires at most 5097 distinct block offsets.")
    # Count integer offsets in the 21-ball via squared planar distances.
    counts = [0]*442
    for a, b in product(range(-21, 22), repeat=2):
        if a*a+b*b <= 441:
            counts[a*a+b*b] += 1
    n = sum(k*sum(counts[:442-i]) for i, k in enumerate(counts))-1
    assert n == 961720
    print("All 961720 possible chart offsets reduce to same block or 80 neighbors.")
    print("16 colors, 256 offsets, all relative rounding cells including ties checked.")


def test_bounds():
    assert R == Q(1, 2**1559) and S/DELTA == DELTA**2/S == Q(1, 2**512)
    assert DELTA/S == PERIOD and max(DELTA**2/2, DELTA*S/H, DELTA**3/2) < R/16
    assert 2*R < DELTA and 2*R < S/2 and 2*S < 7*DELTA
    assert 7*DELTA < 1 and 7*DELTA+49*DELTA**2 <= 8*DELTA
    assert 2*(BLOCK-1) == 62 and 2*BLOCK == 64
    assert 62+10 == 72 and 62+2 == 64 and 2*7 == 14
    C = 2*(14+62*72)+64*72
    assert C == 13564 and C*DELTA**2/S < Q(1, 2**498)
    separation = (S/(2*H*T)-C*DELTA**2)/(1+64*DELTA)
    assert min(DELTA, S, separation) > 192*R
    assert 5*TAU*S < R and 192-Q(1, 2) > 128
    print("Uniform distance before rounding > 192 radii. Final distance > 128.")

    # Shear, frequency bound, localization and cutoff estimates.
    assert D < L and L == 2*D
    assert (D+Q(D, L))**2+2*D**2 <= (4*D)**2
    assert (2*D+1)**3 * L**2 * (4*D)**2 < B
    assert 2+(1+Q(1, L))**2 < 9
    m0 = 1/(4*TAU**2)
    assert m0 == 2**50 and D == 1024*m0
    assert (2*D+1)**3 * 2 < 2**1024
    M, A = 2**20, 64
    U = A*M*B
    assert 9**4 < M and Q(15, 16)**3 > Q(27, 64)
    assert Q(6, 4) <= 2 and Q(6+24, 16) <= 2
    assert U == 2**474 and U*S/DELTA == Q(1, 2**38)
    assert U*S*S <= TAU*S < DELTA and Q(1, 4)+TAU*S < 1
    assert U*(S+2*S*S/DELTA) <= DELTA and 2-3*DELTA > 0
    E = U*(4*S/DELTA+2*S*S/DELTA**2)
    assert E < 1
    assert 32*DELTA*B == Q(1, 2**571)
    trace = Q(1, 2)-32*DELTA*B
    assert trace > 0 and 4-A*Q(27, 64)*trace+2 < -7
    print("Fourier, cutoff and derivative constants passed. Trace upper bound < -7.")

    assert 6*DELTA+3*TAU*S <= 7*DELTA
    assert 2-6*DELTA-49*DELTA**2 > 1 and 1+39*DELTA < 2
    assert 13*(TAU*S)**2 < (R/2)**2
    assert (2*DELTA)**2*(3+2*DELTA)/2 <= 8*DELTA**2
    assert 8+49+14 == 71 and 71*DELTA**2 < R/8
    assert 4*Q(1, 16)**2 == Q(1, 8)**2
    assert (Q(1, 2)+Q(1, 4))**2+Q(1, 4) == Q(13, 16) < 1
    assert Q(1, 2)+R/2 < 1-5*R/4
    assert 1/(2*R) == 2**1558
    print("Coverage < R/2. Slice budget 13/16. The product misses the union strictly.")


def test_blocks_and_centers():
    # Independent rational recomputation on an adjacent cube of all 16 colors.
    # These anchors test positive, negative and large residues, including half ties.
    base = (Z//32, -2*(PERIOD//763), UNIT//(2*H), 2*(PERIOD//139))
    edges = ties = 0
    for color in COLORS:
        p = add(base, color)
        beta = offset(p)
        forbidden = set()
        for h in EARLIER[color]:
            q = add(p, h)
            # Reconstruct targets from physical anchors instead of the modular formula.
            x = mul(BLOCK*DELTA, p)
            y = mul(BLOCK*DELTA, q)
            translate = (dot(frame_e(x), y), dot(turn(frame_e(x)), y))
            target = add(mul(Q(1, H*T), offset(q)), mul(1/S, translate))
            scaled = mul(H*T, target)
            ties += int(any(z % 1 == Q(1, 2) for z in scaled))
            forbidden.add(tuple(nearest(z) % T for z in scaled))
            diff = sub(beta, scaled)
            assert sum((z-T*nearest(z/T))**2 for z in diff) >= Q(1, 4)
            edges += 1
        assert beta == min(set(product(range(T), repeat=2))-forbidden)
    assert edges == 640 and ties > 0
    print("Sample check of 640 directed earlier-neighbor constraints including", ties, "ties.")
    offset.cache_clear()

    # All four sides of a block seam near the pole, plus a nonzero shear height.
    centers = []
    for u, v in ((0, 0), (1, 0), (-1, 0), (31, 0), (32, 0), (0, -1), (1, 1)):
        m = (Z, 0, u, v)
        reference = 32 if u in (31, 32) else 0
        k, ell = (reference-u)*PERIOD, -v*PERIOD
        j = -k//L
        ph, q = coordinates(m, k, ell, j)
        assert q[2] == 0
        if u == v == 0:
            assert ph == (0, 0)
        if (u, v) == (1, 0):
            assert ph == (0, Q(1, H))
        eights = center_eighths(m, k, ell, j)
        assert norm2(sub(mul(Q(1, 8), eights), mul(1/R, rational_lift(m, q)))) <= Q(1, 8)**2
        centers.append(eights)
    assert centers[0] == (8*2**1559, 0, 0, 0)
    assert sub(centers[1], centers[0]) == (0, 0, 0, 8*8192)
    assert sub(centers[3], centers[4]) == (0, 0, 0, 8*252928)
    m = (Z, 0, 0, 0)
    assert coordinates(m, 1, -1, 0)[1] == (1, -1, Q(1, L))
    centers.append(center_eighths(m, 1, -1, 0))
    # A chart far from the pole with nonintegral determinant translations.
    m = (Z//2+1, -Z//2, Z//2-1, Z//2)
    ph, q = coordinates(m, -5, 2, 1)
    assert q[2] == 1-Q(5, L) and all(0 <= x < 1 for x in ph)
    centers.append(center_eighths(m, -5, 2, 1))
    for i, u in enumerate(centers):
        assert norm2(u) > (8*(2**1558+2))**2
        for v in centers[:i]:
            assert norm2(sub(u, v)) > (8*128)**2

    # Retain equality at the cap. Reject points just beyond it and bad charts.
    coordinates((Z, 0, 0, 0), 0, 0, 7*PERIOD)
    for bad in ((ZERO, 0, 0, 0), ((Z, 0, 0, 0), 0, 0, 7*PERIOD+1)):
        try:
            coordinates(*bad)
        except ValueError:
            continue
        raise AssertionError("invalid index accepted")
    print("Repaired pole-pair distance 8192. Cross-block sample distance 252928.")
    print("Nine exact dyadic centers, their 36 pair distances and cap tests passed.")


def generate(args):
    def index(text):
        if text == "Z":
            return Z
        if text == "-Z":
            return -Z
        return int(text)

    m = tuple(index(a) for a in args[:4])
    k, ell, j = map(int, args[4:])
    ph, q = coordinates(m, k, ell, j)
    result = center_eighths(m, k, ell, j)
    print("phase =", tuple(map(str, ph)))
    print("q =", tuple(map(str, q)))
    print("8 * center =", result)
    print("radius = 1. Append zero coordinates in higher dimensions.")


def main():
    if len(sys.argv) == 9 and sys.argv[1] == "--index":
        try:
            generate(sys.argv[2:])
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        return
    if len(sys.argv) != 1:
        raise SystemExit("Usage: verify_congruent.py [--index m1 m2 m3 m4 k ell j]  (Z = 2^1024)")
    test_initial_failure()
    test_identities()
    test_local_rule()
    test_bounds()
    test_blocks_and_centers()
    print("PASS. Uniform arithmetic and selected instances only. Hull inclusion is analytic.")


if __name__ == "__main__":
    main()
