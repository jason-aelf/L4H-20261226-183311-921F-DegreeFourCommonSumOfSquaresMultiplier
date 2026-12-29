"""Replay the exact two-subset Specht crossed-coefficient obstruction."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import lcm
from pathlib import Path

DEGREES = (2, 2, 2, 1, 1)
KEEP = (0, 1, 2, 4)
BRANCH = (0, 1, 2, 3)
J = (0, 1, 2)
DIMENSION = 5
PAIR = tuple(combinations(range(5), 2))





def mul(left, right):
    result = defaultdict(int)
    for exponent_a, value_a in left.items():
        for exponent_b, value_b in right.items():
            power = tuple(i + j for i, j in zip(exponent_a, exponent_b))
            result[power] += value_a * value_b
    return {power: value for power, value in result.items() if value}


def add_all(terms):
    result = defaultdict(int)
    for poly in terms:
        for exponent, coefficient in poly.items():
            result[exponent] += coefficient
    return {e: c for e, c in result.items() if c}


def real_expansion(a, degrees, index, count):
    options = []
    for p, d in zip(a, degrees):
        coefficients = [1]
        for sign in (1,) * p + (-1,) * (d-p):
            coefficients = [
                (coefficients[k] if k < len(coefficients) else 0) +
                (sign * coefficients[k-1] if k else 0)
                for k in range(len(coefficients) + 1)
            ]
        options.append([(y,c) for y,c in enumerate(coefficients) if c])
    for terms in product(*options):
        exponent = tuple(k for d,(y,_) in zip(degrees,terms) for k in (d-y,y))
        exponent += tuple(index.count(j) for j in range(count))
        parity = sum(y for y,_ in terms) % 4
        coefficient = (-1) ** (parity // 2)
        for _,c in terms:
            coefficient *= c
        yield exponent, parity % 2, coefficient


def real_part(f, imaginary=False):
    return {e: c for e,p,c in f if p == imaginary}


def incidence_kernel(n, subsets):
    rows = [[Fraction(i in pair) for pair in subsets] for i in range(n)]
    pivots = []
    for j in range(len(subsets)):
        i = next((i for i in range(len(pivots), n) if rows[i][j]), None)
        if i is None:
            continue
        k = len(pivots)
        rows[k], rows[i] = rows[i], rows[k]
        scale = rows[k][j]
        rows[k] = [x / scale for x in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[j]:
                rows[i] = [x - row[j] * y for x, y in zip(row, rows[k])]
        pivots.append(j)
    result = []
    for j in range(len(subsets)):
        if j not in pivots:
            v = [Fraction(0)] * len(subsets)
            v[j] = 1
            for i,k in enumerate(pivots):
                v[k] = -rows[i][j]
            scale = lcm(*(x.denominator for x in v))
            result.append([int(x*scale) for x in v])
    assert len(result) == 5
    assert all(sum(v[j] for j,S in enumerate(subsets) if i in S)==0 for i in range(n) for v in result)
    return result


def target(complex_section):
    nvars = 8 + DIMENSION
    one = {(0,) * nvars: 1}
    variables = [{tuple(int(i == j) for i in range(nvars)): 1} for j in range(nvars)]
    cols = [variables[2*i:2*i+2] for i in range(4)]
    cols += [[one, one if complex_section else {}]]
    gram = []
    for a in cols:
        row = []
        for b in cols:
            if complex_section:
                b = list(reversed(b))
            row.append(add_all(mul(x, y) for x, y in zip(a, b)))
        gram.append(row)

    zs = variables[8:]
    basis = incidence_kernel(5, PAIR)
    z = [add_all({next(iter(zs[j])): v[i]} for j,v in enumerate(basis) if v[i])
         for i in range(10)]
    norms = [[mul(t,t) for b in z for t in [add_all((a, {e:-c for e,c in b.items()}))]] for a in z]

    def weights(indices, image):
        w = one
        for i,j in zip(indices, image):
            w = mul(w, gram[i][j])
            if not w:
                break
        return w

    gap_terms, branch_terms = [], []
    for sigma in permutations(range(5)):
        pairs = [PAIR.index(tuple(sorted((sigma[i], sigma[j])))) for i,j in PAIR]
        diff = add_all(norms[i][j] for i,j in enumerate(pairs))
        gap_terms.append(mul(weights(range(5), sigma),diff))
        if sigma[-1] == 4:
            branch_terms.append(mul(weights(BRANCH,sigma[:4]),diff))
    principal = add_all(weights(KEEP,sigma) for sigma in permutations(KEEP))
    lower = add_all(weights(J,sigma) for sigma in permutations(J))
    result = add_all((mul(principal,add_all(branch_terms)),mul(lower,add_all(gap_terms))))
    if not complex_section:
        return result
    return {(e[:8:2], tuple(i for i,d in enumerate(e[8:]) for _ in range(d))): c
            for e,c in result.items()}


def check_positive_semidefinite(triangle, size):
    matrix = [[0] * size for _ in range(size)]
    for (i, j), value in zip(combinations_with_replacement(range(size), 2), triangle):
        matrix[i][j] = matrix[j][i] = value
    assert len(triangle) == size * (size + 1) // 2
    previous_pivot = 1
    rank = 0
    for i in range(size):
        pivot = matrix[i][i]
        assert pivot >= 0, ("negative pivot", i)
        if not pivot:
            assert all(not matrix[i][j] for j in range(i + 1, size)), ("nonzero row", i)
            continue
        for j in range(i + 1, size):
            for k in range(j, size):
                numerator = pivot * matrix[j][k] - matrix[i][j] * matrix[i][k]
                matrix[j][k], remainder = divmod(numerator, previous_pivot)
                assert not remainder
        previous_pivot = pivot
        rank += 1
    return rank


def verify_positive_definite(triangle, dimension, denominator):
    """Prove strict positivity by a diagonally shifted integer approximation."""
    assert len(triangle) == dimension * (dimension + 1) // 2
    scale = 2**24
    approximate = []
    for (i, j), value in zip(combinations_with_replacement(range(dimension), 2), triangle):
        rounded = (scale * value + denominator // 2) // denominator
        assert abs(denominator * rounded - scale * value) <= denominator
        approximate.append(rounded - (dimension if i == j else 0))
    assert check_positive_semidefinite(approximate, dimension) == dimension
    return dimension


def transformed(feature, sigma, coordinates):
    polynomial = defaultdict(int)
    for powers, index, value in feature:
        exponents = tuple(powers[sigma.index(i)] for i in range(5))
        for k, coefficient in enumerate(coordinates[index]):
            polynomial[exponents, k] += value * coefficient
    return {term: c for term, c in polynomial.items() if c}


def hermitian_product(answer, left, right, entry):
    for (a, j), value_a in left.items():
        for (b, k), value_b in right.items():
            powers = tuple(x + d - y for x, d, y in zip(a[:4], DEGREES, b[:4]))
            answer[powers, tuple(sorted((j, k)))] += entry * value_a * value_b


def verify(certificate, rhs):
    denominator = certificate["denominator"]
    assert type(denominator) is int and denominator > 0
    bases = certificate["blocks"]
    triangles = certificate["triangles"]
    assert len(bases) == len(triangles) == 10
    basis = incidence_kernel(5, PAIR)
    accumulated = defaultdict(int)
    ranks = []
    for block, triangle in zip(bases, triangles):
        features = block["features"]
        weight = block["weight"]
        assert features
        assert all(type(entry) is int for entry in triangle)
        ranks.append(verify_positive_definite(triangle, len(features), denominator))
        for feature in features:
            for powers, j, c in feature:
                assert len(powers) == 5 and 2 * sum(powers) - 8 == weight
                assert all(type(x) is int and 0 <= x <= d for x, d in zip(powers, DEGREES))
                assert type(j) is int and 0 <= j < DIMENSION and type(c) is int
        for ordering in permutations(J):
            sigma = ordering + (3, 4)
            images = [PAIR.index(tuple(sorted((sigma[i], sigma[j])))) for i, j in PAIR[5:]]
            coordinates = [[vector[k] for vector in basis] for k in images]
            structure = [transformed(feature, sigma, coordinates) for feature in features]
            pairs = combinations_with_replacement(range(len(structure)), 2)
            for (i, j), entry in zip(pairs, triangle):
                hermitian_product(accumulated, structure[i], structure[j], entry)
                if i != j:
                    hermitian_product(accumulated, structure[j], structure[i], entry)
    assert ranks == [17, 34, 15, 14, 27, 12, 6, 12, 5, 1]
    result = {entry: coefficient for entry, coefficient in accumulated.items() if coefficient}
    assert result == {entry: 6 * denominator * coefficient for entry, coefficient in rhs.items()}
    print(f"Verified all {len(result)} nonzero coefficients and positive block ranks {ranks}")


def main():
    rhs = target(True)
    real = target(False)
    output_degrees = tuple(2 * degree for degree in DEGREES[:4])
    reconstructed = add_all(
        {exponent: coefficient * weight for exponent, weight in real_part(
            real_expansion(powers, output_degrees, index, DIMENSION)
        ).items()} for (powers, index), coefficient in rhs.items()
    )
    assert reconstructed == {e: 256 * c for e, c in real.items()}
    certificate = json.loads(Path(__file__).with_name("gram.json").read_text())
    verify(certificate, rhs)


if __name__ == "__main__":
    main()
