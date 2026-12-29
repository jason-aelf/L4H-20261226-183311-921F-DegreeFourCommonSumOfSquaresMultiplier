"""Independently check the planar SOS certificates over exact integers."""
import argparse
from collections import defaultdict
from itertools import combinations_with_replacement, permutations
import json
from pathlib import Path

MATCHINGS = (
    frozenset((frozenset((0, 1)), frozenset((2, 3)))),
    frozenset((frozenset((0, 2)), frozenset((1, 3)))),
    frozenset((frozenset((0, 3)), frozenset((1, 2)))),
)


def clean(poly):
    return {k: v for k, v in poly.items() if v}


def total(polys):
    out = defaultdict(int)
    for p in polys:
        for k, v in p.items():
            out[k] += v
    return clean(out)


def scale(p, c):
    return clean({k: c * v for k, v in p.items()})


def multiply(p, q):
    out = defaultdict(int)
    for a, x in p.items():
        for b, y in q.items():
            out[tuple(i + j for i, j in zip(a, b))] += x * y
    return clean(out)


def multiplied(polys, one):
    ans = one
    for p in polys:
        ans = multiply(ans, p)
    return ans


def inner(a, b):
    return total(multiply(x, y) for x, y in zip(a, b))


def minors_positive(matrix):
    """Bareiss leading minors are integers; their positivity proves PD."""
    size = len(matrix)
    previous = 1
    for k in range(size):
        pivot = matrix[k][k]
        assert pivot > 0
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                numerator = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, previous)
                assert remainder == 0
        previous = pivot


def audit(path):
    certificate = json.loads(path.read_text())
    shape = certificate["shape"]
    assert shape in ("31", "22", "21")
    n = 3 if shape == "21" else 4
    assert certificate["size"] in (n-1,n)
    paired = shape == "22"
    count = 3 if shape == "31" else 2
    geometry_degree = 2*n
    keep = tuple(range(certificate["size"]))
    degrees = tuple(1 + int(i in keep) for i in range(n))
    dimension = geometry_degree + count
    zero = (0,) * dimension
    one = {zero: 1}
    variables = [
        {tuple(int(i == j) for i in range(dimension)): 1} for j in range(dimension)
    ]
    z = variables[geometry_degree:] + [{}]

    def images(sigma):
        if not paired:
            return sigma
        return tuple(MATCHINGS.index(frozenset(
            frozenset(sigma[i] for i in pair) for pair in matching
        )) for matching in MATCHINGS)

    # Use twice each Gram inner product to maintain integer coefficients.
    gram2 = [
        [total((multiply(variables[2 * i], variables[2 * j + 1]),
                multiply(variables[2 * i + 1], variables[2 * j])))
         for j in range(n)] for i in range(n)
    ]
    norm = inner(z, z)
    gap2 = total(
        multiply(
            multiplied((gram2[i][j] for i, j in enumerate(sigma)), one),
            total((norm, scale(inner(z, [z[j] for j in images(sigma)]), -1))),
        )
        for sigma in permutations(range(n))
    )
    principal = total(
        multiplied((gram2[i][j] for i, j in zip(keep, sigma)), one)
        for sigma in permutations(keep)
    )
    target = scale(multiply(gap2, principal), 2)

    assert len(certificate["blocks"]) == len(certificate["triangles"])
    polynomial = defaultdict(int)
    sizes = []
    for block, triangle in zip(certificate["blocks"], certificate["triangles"]):
        weight = block["weight"]
        assert type(weight) is int and 0 <= weight <= sum(degrees)
        features = []
        conjugates = []
        for terms in block["features"]:
            feature, conjugate = {}, {}
            for a, j, c in terms:
                assert type(c) is int and c and type(j) is int and 0 <= j < count
                assert len(a) == n and all(type(v) is int and 0 <= v <= d for v, d in zip(a, degrees))
                assert 2 * sum(a) - sum(degrees) == weight
                e = tuple(k for v, d in zip(a, degrees) for k in (v, d - v))
                reflected = tuple(k for v,d in zip(a, degrees) for k in (d - v, v))
                coord = tuple(int(i == j) for i in range(count))
                assert e + coord not in feature
                feature[e + coord] = c
                conjugate[reflected + coord] = c
            assert feature
            features.append(feature)
            conjugates.append(conjugate)
        size = len(features)
        sizes.append(size)
        assert size and len(triangle) == size * (size + 1) // 2
        matrix = [[0] * size for _ in range(size)]
        for (i, j), v in zip(combinations_with_replacement(range(size), 2), triangle):
            assert type(v) is int
            matrix[i][j] = matrix[j][i] = v
            terms = [(i, j)] if i == j else [(i, j), (j, i)]
            for a, b in terms:
                for exponent, coefficient in multiply(features[a], conjugates[b]).items():
                    polynomial[exponent] += v * coefficient
        minors_positive(matrix)

    # Expand the action of the stabilizer independently on all columns.
    expanded = defaultdict(int)
    order = 0
    for sigma in permutations(range(n)):
        if {sigma[i] for i in keep} != set(keep):
            continue
        order += 1
        image = [z[i] for i in images(sigma)]
        representation = [total((p, scale(image[-1], -1))) for p in image[:-1]]
        products = {
            (i, j): multiply(representation[i], representation[j])
            for i, j in combinations_with_replacement(range(count), 2)
        }
        for exponent, coefficient in clean(polynomial).items():
            geometry = [0] * geometry_degree
            for i, j in enumerate(sigma):
                geometry[2*j:2*j+2] = exponent[2*i:2*i+2]
            indices = tuple(i for i, d in enumerate(exponent[geometry_degree:]) for _ in range(d))
            for repr_exp, c in products[indices].items():
                expanded[tuple(geometry) + repr_exp[geometry_degree:]] += c * coefficient
    denominator = certificate["denominator"]
    assert type(denominator) is int and denominator > 0
    assert clean(expanded) == scale(target, order * denominator)
    print(path.name, sizes, len(target), denominator, "positive definite; full-variable expansion agrees")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", type=Path)
    args = parser.parse_args()
    paths = args.paths or sorted(Path(__file__).resolve().parent.glob("gram-*.json"))
    assert paths
    for path in paths:
        audit(path)
