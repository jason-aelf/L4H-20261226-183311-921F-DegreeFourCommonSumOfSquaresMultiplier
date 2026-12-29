"""Verify the complete-height retained-column SOS for the standard gap."""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path

DEGREES = (2, 2, 2, 1, 2)
KEEP = (0, 1, 2, 4)
DIMENSION = 4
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


def target(complex_section):
    variable_count = 13
    one = {(0,) * variable_count: 1}
    variables = [
        {tuple(int(i == j) for i in range(variable_count)): 1}
        for j in range(variable_count)
    ]
    first_four = [variables[2*i:2*i+2] + [{}] for i in range(4)]
    height = variables[8]
    columns = first_four + [[one, one if complex_section else {}, height]]
    gram = []
    for a in columns:
        row = []
        for b in columns:
            if complex_section:
                row.append(add_all((mul(a[0], b[1]), mul(a[1], b[0]),
                                    {e: 2*c for e, c in mul(a[2], b[2]).items()})))
            else:
                row.append(add_all(mul(x, y) for x, y in zip(a, b)))
        gram.append(row)
    z = variables[9:] + [{}]
    distances = []
    for a in z:
        row = []
        for b in z:
            delta = add_all((a, {e: -c for e, c in b.items()}))
            row.append(mul(delta, delta))
        distances.append(row)

    def weight(indices, sigma):
        term = one
        for i, j in zip(indices, sigma):
            term = mul(term, gram[i][j])
        return term

    principal = add_all(weight(KEEP, sigma) for sigma in permutations(KEEP))
    gap = add_all(
        mul(weight(range(5), sigma), add_all(distances[i][j] for i, j in enumerate(sigma)))
        for sigma in permutations(range(5))
    )
    result = mul(principal, gap)
    if complex_section:
        return {
            (e[:8:2], tuple(i for i, d in enumerate(e[9:]) for _ in range(d)), e[8]): c
            for e, c in result.items()
        }
    return result


@cache
def orbit(powers, indices, height):
    return tuple(
        (tuple(powers[sigma.index(i)] for i in range(4)),
         tuple(sorted(sigma[i] for i in indices)), height)
        for sigma in (ordering + (3,) for ordering in permutations(range(3)))
    )


def hermitian_product(left, right, off_diagonal):
    result = defaultdict(int)
    for a, j, h, value_a in left:
        for b, k, g, value_b in right:
            powers = tuple(x + d - y for x, d, y in zip(a[:4], DEGREES, b[:4]))
            indices = tuple(sorted((j, k)))
            coefficient = value_a * value_b
            result[powers, indices, h+g] += coefficient
            if off_diagonal:
                reflected = tuple(2*d-x for d, x in zip(DEGREES, powers))
                result[reflected, indices, h+g] += coefficient
    return {e: c for e, c in result.items() if c}


def verify(certificate, rhs):
    denominator = certificate["denominator"]
    assert type(denominator) is int and denominator > 0
    bases = certificate["blocks"]
    triangles = certificate["triangles"]
    assert len(bases) == len(triangles) == 19
    coefficients = defaultdict(int)
    ranks = []
    for block, triangle in zip(bases, triangles):
        features = block["features"]
        weight = block["weight"]
        assert features
        assert all(type(entry) is int for entry in triangle)
        ranks.append(verify_positive_definite(triangle, len(features), denominator))
        for feature in features:
            for powers, j, h, c in feature:
                assert len(powers) == 5 and 2 * sum(powers) - (9 - h) == weight
                assert type(h) is int and 0 <= h <= 2
                degrees = DEGREES[:4] + (2-h,)
                assert all(type(x) is int and 0 <= x <= d for x, d in zip(powers, degrees))
                assert type(j) is int and 0 <= j < DIMENSION and type(c) is int
        assert len({h % 2 for feature in features for _, _, h, _ in feature}) == 1
        pairs = combinations_with_replacement(range(len(features)), 2)
        for (i, j), entry in zip(pairs, triangle):
            partial = hermitian_product(features[i], features[j], i != j)
            for e, c in partial.items():
                for image in orbit(*e):
                    coefficients[image] += entry * c
    assert ranks == [18, 33, 14, 9, 17, 7, 2, 2, 1, 12, 19, 8, 9, 14, 5, 4, 4, 1, 1]
    result = {entry: coefficient for entry, coefficient in coefficients.items() if coefficient}
    assert result == {entry: 6 * denominator * coefficient for entry, coefficient in rhs.items()}
    print(f"Verified all {len(result)} nonzero coefficients and positive block ranks {ranks}")


def main():
    rhs = target(True)
    real = target(False)
    output_degrees = tuple(2 * degree for degree in DEGREES[:4])
    reconstructed = add_all(
        {e[:8] + (height,) + e[8:]: c * v for e, v in real_part(
            real_expansion(powers, output_degrees, index, DIMENSION)
        ).items()} for (powers, index, height), c in rhs.items()
    )
    assert len(rhs) == 4434
    assert reconstructed == {e: 512 * c for e, c in real.items()}
    certificate = json.loads(Path(__file__).with_name("gram.json").read_text())
    verify(certificate, rhs)


if __name__ == "__main__":
    main()
