#!/usr/bin/env python3
"""Exact replay of the finite statements behind the golden frame determinants.

Model: Omega = P^1(F_5) = {0,1,2,3,4,inf}, G = PSL_2(5), N = PGL_2(5), and S the
Paley conference matrix.  Arithmetic is exact: rationals, the field Q(sqrt 5)
(pairs of fractions), and prime fields.  Only the Python standard library is
used.  Every statement replayed here is proved in the manuscript; the program
is replay evidence, not a premise.
"""

from __future__ import annotations

import argparse
import itertools
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "frame_determinants.json"
SCHEMA = "chordal-conference-frame-determinants-v1"
INF = 5
TRIPLES = list(itertools.combinations(range(6), 3))
PAIRS = list(itertools.combinations(range(6), 2))


# ---------------------------------------------------------------- Q(sqrt 5)
class Q5:
    """a + b*r with r^2 = 5 and a, b rational."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    @staticmethod
    def lift(value):
        return value if isinstance(value, Q5) else Q5(value)

    def __add__(self, other):
        other = Q5.lift(other)
        return Q5(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-Q5.lift(other))

    def __rsub__(self, other):
        return Q5.lift(other) - self

    def __mul__(self, other):
        other = Q5.lift(other)
        return Q5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def inverse(self):
        norm = self.a * self.a - 5 * self.b * self.b
        assert norm != 0
        return Q5(self.a / norm, -self.b / norm)

    def __truediv__(self, other):
        return self * Q5.lift(other).inverse()

    def __eq__(self, other):
        other = Q5.lift(other)
        return self.a == other.a and self.b == other.b

    def __hash__(self):
        return hash((self.a, self.b))

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def pair(self):
        return [str(self.a), str(self.b)]


# ---------------------------------------------------------------- the model
def mobius(a, b, c, d):
    def image(z):
        if z == INF:
            return INF if c % 5 == 0 else a * pow(c, -1, 5) % 5
        denominator = (c * z + d) % 5
        if denominator == 0:
            return INF
        return (a * z + b) * pow(denominator, -1, 5) % 5

    return tuple(image(z) for z in range(6))


def compose(left, right):
    return tuple(left[right[i]] for i in range(len(right)))


def closure(generators):
    identity = tuple(range(6))
    seen = {identity}
    frontier = [identity]
    while frontier:
        new = []
        for element in frontier:
            for generator in generators:
                product = compose(generator, element)
                if product not in seen:
                    seen.add(product)
                    new.append(product)
        frontier = new
    return seen


G = closure([mobius(1, 1, 0, 1), mobius(4, 0, 0, 1), mobius(0, 4, 1, 0)])
N = closure([mobius(1, 1, 0, 1), mobius(2, 0, 0, 1), mobius(0, 4, 1, 0)])
TAU = mobius(2, 0, 0, 1)
CHI = {0: 0, 1: 1, 4: 1, 2: -1, 3: -1}
S = [
    [0 if i == j else (1 if INF in (i, j) else CHI[(i - j) % 5]) for j in range(6)]
    for i in range(6)
]


def triple_sign(matrix, triple):
    i, j, k = triple
    return matrix[i][j] * matrix[j][k] * matrix[k][i]


SIGMA = {T: triple_sign(S, T) for T in TRIPLES}


def act_on_triple(permutation, triple):
    return tuple(sorted(permutation[i] for i in triple))


def matmul(left, right):
    return [
        [sum(left[i][k] * right[k][j] for k in range(len(right))) for j in range(len(right[0]))]
        for i in range(len(left))
    ]


def det3(m):
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


# ---------------------------------------------------------------- polynomials
def padd(left, right):
    out = dict(left)
    for monomial, coefficient in right.items():
        out[monomial] = out.get(monomial, 0) + coefficient
    return out


def pmul(left, right):
    out = {}
    for m1, c1 in left.items():
        for m2, c2 in right.items():
            monomial = tuple(a + b for a, b in zip(m1, m2))
            out[monomial] = out.get(monomial, 0) + c1 * c2
    return out


def pscale(poly, scalar):
    return {monomial: scalar * coefficient for monomial, coefficient in poly.items()}


def pclean(poly):
    return {m: c for m, c in poly.items() if not (c == 0)}


def variable(index, count):
    return {tuple(1 if i == index else 0 for i in range(count)): 1}


def ppow(poly, exponent, count):
    out = {tuple([0] * count): 1}
    for _ in range(exponent):
        out = pmul(out, poly)
    return out


def psum(polys):
    out = {}
    for poly in polys:
        out = padd(out, poly)
    return out


# Coordinates on A: y_0..y_4, with x_5 = -(y_0+...+y_4).
X_ON_A = [variable(i, 5) for i in range(5)] + [pscale(psum(variable(i, 5) for i in range(5)), -1)]


def cubic_on_a(coefficient_of_triple):
    """Restriction to A of sum_T coefficient(T) x_T."""
    terms = []
    for T in TRIPLES:
        coefficient = coefficient_of_triple(T)
        product = pmul(pmul(X_ON_A[T[0]], X_ON_A[T[1]]), X_ON_A[T[2]])
        terms.append(pscale(product, coefficient))
    return pclean(psum(terms))


SEGRE = pclean(psum(ppow(X_ON_A[i], 3, 5) for i in range(6)))
CONFERENCE = cubic_on_a(lambda T: SIGMA[T])
MONOMIALS = sorted(
    tuple(sum(1 for v in combo if v == i) for i in range(5))
    for combo in itertools.combinations_with_replacement(range(5), 3)
)


def vector(poly, modulus=None):
    out = [poly.get(m, 0) for m in MONOMIALS]
    return [v % modulus for v in out] if modulus else out


def permute_on_a(poly, permutation):
    """Pull back a cubic on A along the coordinate permutation x_i -> x_{perm(i)}."""
    out = {}
    for monomial, coefficient in poly.items():
        term = {tuple([0] * 5): coefficient}
        for index, exponent in enumerate(monomial):
            for _ in range(exponent):
                term = pmul(term, X_ON_A[permutation[index]])
        out = padd(out, term)
    return pclean(out)


def rank(rows, modulus=None):
    rows = [list(row) for row in rows]
    rank_value = 0
    columns = len(rows[0]) if rows else 0
    for column in range(columns):
        pivot = next(
            (r for r in range(rank_value, len(rows)) if (rows[r][column] % modulus if modulus else rows[r][column]) != 0),
            None,
        )
        if pivot is None:
            continue
        rows[rank_value], rows[pivot] = rows[pivot], rows[rank_value]
        lead = rows[rank_value][column]
        inverse = pow(lead, -1, modulus) if modulus else Fraction(1) / lead
        rows[rank_value] = [v * inverse % modulus if modulus else v * inverse for v in rows[rank_value]]
        for r in range(len(rows)):
            if r != rank_value and rows[r][column] != 0:
                factor = rows[r][column]
                rows[r] = [
                    (a - factor * b) % modulus if modulus else a - factor * b
                    for a, b in zip(rows[r], rows[rank_value])
                ]
        rank_value += 1
    return rank_value


# ---------------------------------------------------------------- checks
def check_model():
    assert len(G) == 60 and len(N) == 120 and TAU in N and TAU not in G
    square = matmul(S, S)
    assert square == [[5 if i == j else 0 for j in range(6)] for i in range(6)]
    for g in G:
        assert all(SIGMA[act_on_triple(g, T)] == SIGMA[T] for T in TRIPLES)
    for n in N - G:
        assert all(SIGMA[act_on_triple(n, T)] == -SIGMA[T] for T in TRIPLES)
    orbits = set()
    for T in TRIPLES:
        orbits.add(frozenset(act_on_triple(g, T) for g in G))
    assert sorted(len(o) for o in orbits) == [10, 10]
    assert all(len({SIGMA[T] for T in o}) == 1 for o in orbits)
    assert len({act_on_triple(n, TRIPLES[0]) for n in N}) == 20
    for pair in PAIRS:
        assert sum(SIGMA[tuple(sorted(pair + (z,)))] for z in range(6) if z not in pair) == 0
    row_products = set()
    for i in range(6):
        product = 1
        for j in range(6):
            if j != i:
                product *= S[i][j]
        row_products.add(product)
    assert row_products == {1}
    return {"conference_matrix": S, "matrix_square_is_five_identity": True,
            "group_orders": [60, 120], "triple_orbit_sizes": [10, 10]}


def check_twelve_two_graphs():
    """All two-graphs on six points, by Seidel matrices with first row positive."""
    conference = []
    for bits in itertools.product((1, -1), repeat=10):
        matrix = [[0] * 6 for _ in range(6)]
        for j in range(1, 6):
            matrix[0][j] = matrix[j][0] = 1
        for value, (i, j) in zip(bits, itertools.combinations(range(1, 6), 2)):
            matrix[i][j] = matrix[j][i] = value
        if all(
            sum(matrix[i][k] * matrix[k][j] for k in range(6)) == 0
            for i in range(6) for j in range(i + 1, 6)
        ):
            conference.append(tuple(triple_sign(matrix, T) for T in TRIPLES))
    assert len(conference) == 12
    ours = tuple(SIGMA[T] for T in TRIPLES)
    opposite = tuple(-v for v in ours)
    assert ours in conference and opposite in conference
    stabilizer, extended = set(), set()
    orbit = set()
    for permutation in itertools.permutations(range(6)):
        image = [0] * 20
        for index, T in enumerate(TRIPLES):
            image[TRIPLES.index(act_on_triple(permutation, T))] = ours[index]
        image = tuple(image)
        orbit.add(image)
        if image == ours:
            stabilizer.add(permutation)
        if image in (ours, opposite):
            extended.add(permutation)
    assert orbit == set(conference)
    assert stabilizer == G and extended == N
    return {"conference_two_graphs_on_six_points": 12, "stabilizer_order": 60,
            "stabilizer_up_to_sign_order": 120}


def check_pencil_dimension():
    """Rank of the Reynolds projector on cubics on A, over Q and several primes."""
    images = []
    for monomial in MONOMIALS:
        total = {}
        for g in G:
            total = padd(total, permute_on_a({monomial: Fraction(1)}, g))
        images.append(vector(pclean(total)))
    ranks = {"0": rank(images)}
    for prime in (7, 11, 13, 17, 19):
        ranks[str(prime)] = rank([[int(v) % prime for v in row] for row in images], prime)
    assert set(ranks.values()) == {2}
    assert rank([vector(SEGRE), vector(CONFERENCE)]) == 2
    for g in G:
        assert permute_on_a(SEGRE, g) == SEGRE and permute_on_a(CONFERENCE, g) == CONFERENCE
    assert permute_on_a(SEGRE, TAU) == SEGRE
    assert permute_on_a(CONFERENCE, TAU) == pscale(CONFERENCE, -1)
    return {"invariant_cubic_dimension_by_characteristic": ranks}


def golden_projector(sign):
    root = Q5(0, sign)
    return [[(Q5(1 if i == j else 0) + Q5(S[i][j]) / root) * Fraction(1, 2) for j in range(6)]
            for i in range(6)]


def check_frame_determinant():
    out = {}
    for sign in (1, -1):
        root = Q5(0, sign)
        P = golden_projector(sign)
        assert matmul(P, P) == P
        assert sum((P[i][i] for i in range(6)), Q5()) == Q5(3)
        minors = {}
        for T in TRIPLES:
            minor = det3([[P[a][b] for b in T] for a in T])
            assert minor == Q5(Fraction(1, 20)) + root * Fraction(SIGMA[T], 100)
            assert not minor.is_zero()
            minors[T] = minor
        for a in range(6):
            for b in range(6):
                assert P[a][b] * P[a][b] == Q5(Fraction(1, 4) if a == b else Fraction(1, 20))
        left = cubic_on_a(lambda T: minors[T])
        right = pclean(padd(pscale(SEGRE, Q5(Fraction(5, 300))),
                            pscale(CONFERENCE, root * Fraction(3, 300))))
        assert set(left) == set(right) and all(left[m] == right[m] for m in left)
        out["r=%+d*sqrt5" % sign] = "sum_T det(P_T) x_T = (5 s + 3 r c)/300 on A"
    return out


def solve3(basis, target):
    """Coordinates of target in the span of three vectors of Q5^6 (Cramer on rows 0..2 chosen)."""
    for rows in itertools.combinations(range(6), 3):
        matrix = [[basis[c][r] for c in range(3)] for r in rows]
        determinant = det3(matrix)
        if determinant.is_zero():
            continue
        coordinates = []
        for column in range(3):
            replaced = [[target[r] if c == column else basis[c][r] for c in range(3)] for r in rows]
            coordinates.append(det3(replaced) / determinant)
        for r in range(6):
            assert sum((coordinates[c] * basis[c][r] for c in range(3)), Q5()) == target[r]
        return coordinates
    raise AssertionError("dependent basis")


def check_cross_frame():
    plus, minus = golden_projector(1), golden_projector(-1)
    basis_plus = [[plus[i][w] for i in range(6)] for w in range(3)]
    basis_minus = [[minus[i][w] for i in range(6)] for w in range(3)]
    V = [solve3(basis_plus, [plus[i][w] for i in range(6)]) for w in range(6)]
    Vp = [solve3(basis_minus, [minus[i][w] for i in range(6)]) for w in range(6)]
    ratios = set()
    for T in TRIPLES:
        left = det3([[V[w][k] for w in T] for k in range(3)])
        right = det3([[Vp[w][k] for w in T] for k in range(3)])
        product = left * right
        assert not product.is_zero()
        ratios.add((product * SIGMA[T]).pair().__repr__())
    assert len(ratios) == 1
    return {"cross_frame_minor_products": "kappa_T = b * sigma_T with b nonzero, all twenty triples"}


def check_nodes_hessian():
    for w in range(6):
        others = [i for i in range(6) if i != w]
        minor = [[S[w][i] * S[i][j] * S[j][w] if i != j else 0 for j in others] for i in others]
        square = matmul(minor, minor)
        assert square == [[5 - 1 if i == j else -1 for j in range(5)] for i in range(5)]
    return {"deleted_point_minor": "S'^2 = 5I - J at every point"}


def check_sextic_identity():
    """sum w^6 = (w.w)^3/10 + 6 r prod(w) and sum w^4 = 3 (w.w)^2/10 on W_r."""
    out = {}
    for sign in (1, -1):
        root = Q5(0, sign)
        P = golden_projector(sign)
        coordinates = [
            pclean(psum(pscale(variable(k, 3), P[k][w]) for k in range(3))) for w in range(6)
        ]
        norm = pclean(psum(pmul(c, c) for c in coordinates))
        sixth = pclean(psum(ppow(c, 6, 3) for c in coordinates))
        fourth = pclean(psum(ppow(c, 4, 3) for c in coordinates))
        product = {(0, 0, 0): Q5(1)}
        for c in coordinates:
            product = pmul(product, c)
        right6 = pclean(padd(pscale(ppow(norm, 3, 3), Q5(Fraction(1, 10))),
                             pscale(product, root * 6)))
        right4 = pclean(pscale(ppow(norm, 2, 3), Q5(Fraction(3, 10))))
        assert set(sixth) == set(right6) and all(sixth[m] == right6[m] for m in sixth)
        assert set(fourth) == set(right4) and all(fourth[m] == right4[m] for m in fourth)
        out["r=%+d*sqrt5" % sign] = "sextic and quartic identities hold"
    return out


# ---------------------------------------------------------------- prime fields
def projective_points(prime):
    for lead in range(5):
        for tail in itertools.product(range(prime), repeat=4 - lead):
            yield (0,) * lead + (1,) + tail


def gradient_tables(poly, prime):
    tables = []
    for index in range(5):
        table = []
        for monomial, coefficient in poly.items():
            if monomial[index]:
                reduced = list(monomial)
                reduced[index] -= 1
                table.append((tuple(reduced), int(coefficient) * monomial[index] % prime))
        tables.append(table)
    return tables


def evaluate(table, point, prime):
    total = 0
    for monomial, coefficient in table:
        term = coefficient
        for value, exponent in zip(point, monomial):
            if exponent:
                term = term * pow(value, exponent, prime)
        total += term
    return total % prime


def singular_points(poly, prime):
    tables = gradient_tables(poly, prime)
    return [point for point in projective_points(prime)
            if all(evaluate(table, point, prime) == 0 for table in tables)]


def normalize(point, prime):
    lead = next(v for v in point if v % prime)
    inverse = pow(lead, -1, prime)
    return tuple(v * inverse % prime for v in point)


def hessian_rank(poly, point, prime):
    rows = []
    for i in range(5):
        row = []
        for j in range(5):
            total = 0
            for monomial, coefficient in poly.items():
                m = list(monomial)
                factor = int(coefficient)
                for index in (i, j):
                    if m[index] == 0:
                        factor = 0
                        break
                    factor *= m[index]
                    m[index] -= 1
                if factor:
                    term = factor
                    for value, exponent in zip(point, m):
                        if exponent:
                            term = term * pow(value, exponent, prime)
                    total += term
            row.append(total % prime)
        rows.append(row)
    return rank(rows, prime)


def check_prime_census(prime):
    integer = lambda poly: {m: int(c) for m, c in poly.items()}
    segre, conference = integer(SEGRE), integer(CONFERENCE)
    frame = {normalize(tuple((1 - 6 * (i == w)) % prime for i in range(5)), prime) for w in range(6)}
    conference_singular = singular_points(conference, prime)
    assert set(conference_singular) == frame and len(frame) == 6
    assert all(hessian_rank(conference, point, prime) == 4 for point in conference_singular)
    segre_singular = singular_points(segre, prime)
    assert len(segre_singular) == 10
    assert all(hessian_rank(segre, point, prime) == 4 for point in segre_singular)
    record = {"conference_singular_points": 6, "segre_singular_points": 10}
    roots5 = [v for v in range(prime) if v * v % prime == 5 % prime]
    chordal_counts = []
    for root in roots5:
        chordal = pclean({m: (5 * segre.get(m, 0) + 3 * root * conference.get(m, 0)) % prime
                          for m in set(segre) | set(conference)})
        chordal_singular = singular_points(chordal, prime)
        assert len(chordal_singular) == prime + 1
        chordal_counts.append(len(chordal_singular))
        # the singular curve is the set of coordinatewise squares of isotropic vectors of W_r
        inverse_root = pow(root, -1, prime)
        half = pow(2, -1, prime)
        P = [[(int(i == j) + S[i][j] * inverse_root) * half % prime for j in range(6)]
             for i in range(6)]
        squares, tangent_points = set(), set()
        for a, b, c in itertools.product(range(prime), repeat=3):
            if not (a or b or c):
                continue
            w = [(a * P[i][0] + b * P[i][1] + c * P[i][2]) % prime for i in range(6)]
            if sum(v * v for v in w) % prime:
                continue
            point = normalize(tuple(v * v % prime for v in w[:5]), prime)
            squares.add(point)
            if any(v == 0 for v in w):
                assert sum(1 for v in w if v == 0) == 1
                tangent_points.add(point)
        assert squares == set(chordal_singular)
        on_segre = {p for p in squares if evaluate(list(segre.items()), p, prime) == 0}
        on_conference = {p for p in squares if evaluate(list(conference.items()), p, prime) == 0}
        assert on_segre == on_conference == tangent_points
        assert len(tangent_points) == (12 if prime % 5 == 1 else 0)
        record.setdefault("base_points_on_singular_quartic", []).append(len(tangent_points))
    record["sqrt5"] = roots5
    record["chordal_singular_points"] = chordal_counts
    roots3 = [v for v in range(prime) if (v * v + 3) % prime == 0]
    cusp = []
    for root in roots3:
        member = pclean({m: (conference.get(m, 0) + root * segre.get(m, 0)) % prime
                         for m in set(segre) | set(conference)})
        points = singular_points(member, prime)
        cusp.append([len(points), sorted({hessian_rank(member, p, prime) for p in points})])
    if roots3:
        assert all(entry == [5, [3]] for entry in cusp)
    record["sqrt_minus_3"] = roots3
    record["members_c_plus_sqrt_minus_3_s"] = cusp
    return record


def check_member_census(prime):
    """Singular F_p-points of every member s + t c and of c."""
    integer = lambda poly: {m: int(c) for m, c in poly.items()}
    segre, conference = integer(SEGRE), integer(CONFERENCE)
    census = {}
    for t in range(prime):
        member = pclean({m: (segre.get(m, 0) + t * conference.get(m, 0)) % prime
                         for m in set(segre) | set(conference)})
        count = len(singular_points(member, prime))
        if count:
            census[str(t)] = count
    return census


def check_cross_frame_rank_locus(prime=11):
    root = next(v for v in range(prime) if v * v % prime == 5)
    half, inverse_root = pow(2, -1, prime), pow(root, -1, prime)
    plus = [[(int(i == j) + S[i][j] * inverse_root) * half % prime for j in range(6)] for i in range(6)]
    minus = [[(int(i == j) - S[i][j] * inverse_root) * half % prime for j in range(6)] for i in range(6)]
    locus = set()
    for point in projective_points(prime):
        x = list(point) + [0]
        # M(x) = P_+ D_x P_-, a 6 x 6 matrix of rank equal to that of the cross frame
        matrix = [[sum(plus[i][k] * x[k] * minus[k][j] for k in range(6)) % prime for j in range(6)]
                  for i in range(6)]
        if rank(matrix, prime) <= 1:
            locus.add(point)
    expected = {tuple(int(i == w) for i in range(5)) for w in range(5)} | {(1, 1, 1, 1, 1)}
    assert locus == expected
    return len(locus)


# ---------------------------------------------------------------- two-graph identity
def aligned_identity(matrix):
    n = len(matrix)
    defect_squares = 0
    for x, y in itertools.combinations(range(n), 2):
        m = sum(matrix[x][y] * matrix[y][z] * matrix[z][x] for z in range(n) if z not in (x, y))
        assert m == matrix[x][y] * sum(matrix[x][z] * matrix[z][y] for z in range(n))
        defect_squares += m * m
    aligned = 0
    for Q in itertools.combinations(range(n), 4):
        signs = {matrix[a][b] * matrix[b][c] * matrix[c][a] for a, b, c in itertools.combinations(Q, 3)}
        aligned += len(signs) == 1
    assert 6 * defect_squares == 96 * aligned + n * (n - 1) * (n - 2) * (6 - n)
    return aligned, defect_squares


def check_two_graph_identity():
    record = {}
    for n in (4, 5, 6, 7):
        count = 0
        zero_aligned = 0
        for bits in itertools.product((1, -1), repeat=(n - 1) * (n - 2) // 2):
            matrix = [[0] * n for _ in range(n)]
            for j in range(1, n):
                matrix[0][j] = matrix[j][0] = 1
            for value, (i, j) in zip(bits, itertools.combinations(range(1, n), 2)):
                matrix[i][j] = matrix[j][i] = value
            aligned, squares = aligned_identity(matrix)
            count += 1
            if n == 6:
                conference = all(
                    sum(matrix[i][k] * matrix[k][j] for k in range(6)) == 0
                    for i in range(6) for j in range(i + 1, 6))
                assert (aligned == 0) == conference
                zero_aligned += aligned == 0
        record[str(n)] = {"two_graphs_checked": count}
        if n == 6:
            record[str(n)]["without_aligned_four_set"] = zero_aligned
    state = 20261209
    for n in (8, 9, 10, 11, 12):
        for _ in range(40):
            matrix = [[0] * n for _ in range(n)]
            for i, j in itertools.combinations(range(n), 2):
                state = (state * 6364136223846793005 + 1442695040888963407) % 2**64
                matrix[i][j] = matrix[j][i] = 1 if (state >> 40) & 1 else -1
            aligned_identity(matrix)
        record[str(n)] = {"pseudorandom_seidel_matrices_checked": 40}
    return record


# ---------------------------------------------------------------- lattices
def paley(q):
    squares = {v * v % q for v in range(1, q)}
    matrix = [[0] * (q + 1) for _ in range(q + 1)]
    for i in range(q):
        matrix[i][q] = matrix[q][i] = 1
        for j in range(q):
            if i != j:
                matrix[i][j] = 1 if (i - j) % q in squares else -1
    return matrix


def rook_conference():
    vertices = list(itertools.product(range(3), repeat=2))
    matrix = [[0] * 10 for _ in range(10)]
    for i, u in enumerate(vertices):
        matrix[i][9] = matrix[9][i] = 1
        for j, v in enumerate(vertices):
            if i != j:
                matrix[i][j] = -1 if (u[0] == v[0] or u[1] == v[1]) else 1
    return matrix


def check_lattice(matrix):
    n = len(matrix)
    assert n % 4 == 2
    assert matmul(matrix, matrix) == [[n - 1 if i == j else 0 for j in range(n)] for i in range(n)]
    negatives = {sum(1 for v in row if v == -1) % 2 for row in matrix}
    assert len(negatives) == 1
    # phi e_j is a half-odd vector; phi(1/2) lies in Z^n + Z(1/2); phi D_n lies in D_n.
    for j in range(n):
        assert all((int(i == j) + matrix[i][j]) % 2 == 1 for i in range(n))
    doubled = [1 + sum(matrix[i]) for i in range(n)]          # entries of 4 * phi(1/2)
    assert all(v % 2 == 0 for v in doubled) and len({v % 4 for v in doubled}) == 1
    for i, j in itertools.combinations(range(n), 2):
        image = [int(k == i) + int(k == j) + matrix[k][i] + matrix[k][j] for k in range(n)]
        assert all(v % 2 == 0 for v in image) and (sum(image) // 2) % 2 == 0
    return {"order": n, "m": (n - 2) // 4, "mod_two_algebra": "F_4" if (n - 2) // 4 % 2 else "F_2 x F_2"}


def signed_lift(permutation):
    """Signs d with d_i d_j S[g i][g j] = S[i][j]; returns the signed permutation matrix."""
    signs = [1] * 6
    for j in range(1, 6):
        signs[j] = S[0][j] * S[permutation[0]][permutation[j]]
    assert all(signs[i] * signs[j] * S[permutation[i]][permutation[j]] == S[i][j]
               for i in range(6) for j in range(6) if i != j)
    matrix = [[0] * 6 for _ in range(6)]
    for i in range(6):
        matrix[permutation[i]][i] = signs[i]
    assert matmul(matrix, S) == matmul(S, matrix)
    return matrix


def check_binary_module():
    """M = D_6^dual / 2 D_6^dual in the basis h = 1/2, e_1, ..., e_5 (so e_0 = 2h - e_1 - ... - e_5)."""

    def reduce(vector2):
        """vector2 = twice a vector of D_6^dual (integer entries of equal parity) -> F_2^6."""
        half = vector2[0] % 2                       # coefficient of h modulo 2 comes from parity
        integral = [(v - half) // 2 for v in vector2]   # v = half*h + integral, integral in Z^6
        coefficient_h = (half + 2 * integral[0]) % 2
        return tuple([coefficient_h] + [(integral[i] - integral[0]) % 2 for i in range(1, 6)])

    basis2 = [[1] * 6] + [[2 * int(i == j) for i in range(6)] for j in range(1, 6)]

    def induced(matrix2_action):
        return [reduce(matrix2_action(b)) for b in basis2]

    def apply(columns, vec):
        out = [0] * 6
        for coefficient, column in zip(vec, columns):
            if coefficient:
                out = [(a + b) % 2 for a, b in zip(out, column)]
        return tuple(out)

    phi = induced(lambda b: [(b[i] + sum(S[i][k] * b[k] for k in range(6))) // 2 for i in range(6)])
    for b in basis2:
        assert all((b[i] + sum(S[i][k] * b[k] for k in range(6))) % 2 == 0 for i in range(6))
    vectors = list(itertools.product((0, 1), repeat=6))
    for vec in vectors:
        twice = apply(phi, apply(phi, vec))
        assert tuple((a + b + c) % 2 for a, b, c in zip(twice, apply(phi, vec), vec)) == (0,) * 6
    actions = {}
    for g in G:
        lift = signed_lift(g)
        actions[g] = induced(lambda b, lift=lift: [sum(lift[i][k] * b[k] for k in range(6)) for i in range(6)])
        for vec in vectors[:8]:
            assert apply(phi, apply(actions[g], vec)) == apply(actions[g], apply(phi, vec))
    fixed = [vec for vec in vectors if all(apply(actions[g], vec) == vec for g in G)]
    assert fixed == [(0,) * 6]
    commutators = {tuple((a + b) % 2 for a, b in zip(apply(actions[g], vec), vec))
                   for g in G for vec in vectors}
    span = {(0,) * 6}
    for c in commutators:
        span |= {tuple((a + b) % 2 for a, b in zip(c, s)) for s in span}
    heart = {vec for vec in vectors if vec[0] == 0 and sum(vec[1:]) % 2 == 0}
    assert span == heart and len(heart) == 16
    assert all(apply(phi, vec) in heart for vec in heart)
    # image of D_6 is the heart
    d6_image = set()
    for i, j in itertools.combinations(range(6), 2):
        d6_image.add(reduce([2 * (int(k == i) + int(k == j)) for k in range(6)]))
    assert d6_image <= heart
    # an outer permutation conjugates phi restricted to the heart to phi + 1
    tau_action = induced(lambda b: [b[TAU.index(i)] for i in range(6)])
    for vec in heart:
        moved = apply(tau_action, apply(phi, vec))
        expected = apply(phi, apply(tau_action, vec))
        assert moved == tuple((a + b) % 2 for a, b in zip(expected, apply(tau_action, vec)))
    return {"fixed_vectors": 1, "commutator_submodule_size": 16,
            "phi_satisfies": "x^2 + x + 1", "outer_conjugation": "phi -> phi + 1 on the heart"}


def build_certificate():
    certificate = {
        "schema": SCHEMA,
        "model": check_model(),
        "two_graphs": check_twelve_two_graphs(),
        "pencil": check_pencil_dimension(),
        "frame_determinant": check_frame_determinant(),
        "cross_frame": check_cross_frame(),
        "node_hessian": check_nodes_hessian(),
        "sextic_identity": check_sextic_identity(),
        "prime_field_census": {str(p): check_prime_census(p) for p in (7, 11, 13)},
        "member_census_f11": check_member_census(11),
        "rank_at_most_one_locus_size": check_cross_frame_rank_locus(11),
        "aligned_four_set_identity": check_two_graph_identity(),
        "lattices": [check_lattice(m) for m in (paley(5), rook_conference(), paley(13), paley(17), paley(29))],
        "binary_module": check_binary_module(),
        "scope": "replay of statements proved in the manuscript; prime-field censuses are illustrations",
    }
    certificate["conference_matrix"] = certificate["model"]["conference_matrix"]
    certificate["matrix_square_is_five_identity"] = True
    return certificate


def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rendered = json.dumps(build_certificate(), indent=2, sort_keys=True) + "\n"
    if args.write:
        OUTPUT.write_text(rendered, encoding="utf-8")
        print(f"wrote {OUTPUT.name}")
    else:
        if not OUTPUT.exists() or OUTPUT.read_text(encoding="utf-8") != rendered:
            raise SystemExit("stale certificate")
        print("CHECK OK (FRAME_DETERMINANTS_REPLAYED)")


if __name__ == "__main__":
    main()
