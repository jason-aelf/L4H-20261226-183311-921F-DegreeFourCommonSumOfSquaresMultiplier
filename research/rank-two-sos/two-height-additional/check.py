"""Replay two-height certificates for the higher Specht shapes."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import json
from math import lcm
from pathlib import Path

NUM_GEOMETRY = 8
PAIR = tuple(combinations(range(5), 2))
INDEX = {pair: i for i, pair in enumerate(PAIR)}
PAIRS = PAIR
CURL_COORDINATES = [i for i, (a, b) in enumerate(PAIR) if b < 4]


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


def embedding(shape):
    if shape != "311":
        return incidence_kernel(5,PAIRS), list(range(5,10))
    # Divergence-free antisymmetric matrices are wedge^2 of the
    # standard module. The six edges among indices 0 through 3 are free.
    basis=[]
    for i in CURL_COORDINATES:
        a,b=PAIRS[i]
        v=[0]*10
        v[i]=1
        v[INDEX[a,4]]=-1
        v[INDEX[b,4]]=1
        basis.append(v)
    return basis,CURL_COORDINATES


def signed_image(shape,sigma):
    sign=(-1)**sum(a>b for a,b in combinations(sigma,2)) if shape=="221" else 1
    for a,b in PAIRS:
        x,y=sigma[a],sigma[b]
        coefficient = -sign if shape=="311" and x>y else sign
        yield INDEX[tuple(sorted((x,y)))],coefficient


def coordinate_count(shape32):
    return 6 if shape32 == "311" else 5 if shape32 else 4


def representation(shape32, variables):
    if not shape32:
        return variables + [{}]
    basis = embedding(shape32)[0] if isinstance(shape32,str) else incidence_kernel(5, PAIR)
    return [add_all({next(iter(variables[j])): v[i]}
                    for j, v in enumerate(basis) if v[i])
            for i in range(10)]


def polynomial(shape32, omit):
    size = NUM_GEOMETRY + coordinate_count(shape32)
    one = {(0,) * size: 1}
    variables = [{tuple(int(i == j) for i in range(size)): 1} for j in range(size)]
    frames = [[one, {}, {}], [{}, one, {}],
              [variables[0], variables[1], {}], variables[2:5], variables[5:8]]
    gram = [[add_all(mul(x, y) for x, y in zip(a, b)) for b in frames] for a in frames]
    z = representation(shape32, variables[NUM_GEOMETRY:])
    squares = []
    for x in z:
        row = []
        for y in z:
            d = add_all((x, {e: -c for e, c in y.items()}))
            negative = add_all((x, y))
            row.append({1:mul(d,d),-1:mul(negative,negative)})
        squares.append(row)

    def weights(indices, image):
        result = one
        for i, j in zip(indices, image):
            result = mul(result, gram[i][j])
            if not result:
                break
        return result

    keep = tuple(i for i in range(5) if i != omit)
    principal = add_all(weights(keep, b) for b in permutations(keep))
    gap = []
    for sigma in permutations(range(5)):
        image = ([PAIR.index(tuple(sorted((sigma[i], sigma[j])))) for i,j in PAIR]
                 if shape32 else sigma)
        signed = list(signed_image(shape32,sigma)) if isinstance(shape32,str) else [(j,1) for j in image]
        d = add_all(squares[i][j][sign] for i,(j,sign) in enumerate(signed))
        gap.append(mul(weights(range(5), sigma), d))
    return mul(principal, add_all(gap))


def verify(certificate, rhs, shape, omitted):
    denominator = certificate["denominator"]
    assert type(denominator) is int and denominator > 0
    bases = certificate["blocks"]
    triangles = certificate["triangles"]
    assert len(bases) == len(triangles) == (4 if omitted == 4 else 8)
    coefficients = defaultdict(int)
    ranks = []
    for block, triangle in zip(bases, triangles):
        features = block["features"]
        assert all(type(entry) is int for entry in triangle)
        ranks.append(verify_positive_definite(triangle, len(features), denominator))
        for feature in features:
            for a, c in feature:
                assert len(a) == 8 + coordinate_count(shape)
                assert all(type(k) is int and k >= 0 for k in a)
                assert sum(a[:2]) == (1 if omitted == 2 else 2)
                assert sum(a[2:5]) == 2
                assert sum(a[5:8]) == (1 if omitted == 4 else 2)
                assert sum(a[8:]) == 1
                assert type(c) is int
        features = [{tuple(e): c for e,c in feature} for feature in features]
        for (i, j), entry in zip(combinations_with_replacement(range(len(features)), 2), triangle):
            factor = 1 if i == j else 2
            for e, c in mul(features[i], features[j]).items():
                coefficients[e] += factor * entry * c
    expected = {
        (True, 2): [32, 26, 37, 34, 37, 34, 30, 28],
        (True, 4): [43, 52, 52, 39],
        ("311", 0): [90, 92, 70, 68, 70, 68, 80, 80],
        ("311", 2): [46, 44, 55, 56, 55, 56, 46, 44],
        ("311", 4): [68, 82, 82, 62],
        ("221", 0): [68, 82, 59, 57, 59, 57, 64, 70],
        ("221", 2): [40, 38, 43, 50, 43, 50, 38, 36],
        ("221", 4): [57, 69, 69, 52],
    }
    assert ranks == expected[shape, omitted]
    coefficients = {e: c for e, c in coefficients.items() if c}
    assert coefficients == {key: c * denominator for key, c in rhs.items()}
    print(f"Verified all {len(rhs)} nonzero coefficients and positive block ranks {ranks}")


if __name__ == "__main__":
    for shape in (True, "311", "221"):
        name = "32" if shape is True else shape
        omissions = (0, 2, 4) if isinstance(shape, str) else (2, 4)
        for omitted in omissions:
            path = Path(__file__).with_name(f"gram-{name}-{omitted + 1}.json")
            print(f"shape {name}, omitted {omitted + 1}")
            verify(json.loads(path.read_text()), polynomial(shape, omitted), shape, omitted)
