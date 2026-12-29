"""Direct exact audit of unrestricted Gram certificates in five complex columns."""
import argparse
from collections import defaultdict
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path

# Fixed coordinate embedding. In lexicographic two-subset order,
# the final five coordinates are free and the first five solve Jw=0.
EMBEDDING = (
    (0, 1, -1, 0, -1, 1, 0, 0, 0, 0),
    (0, 1, 0, -1, -1, 0, 1, 0, 0, 0),
    (1, 0, -1, 0, -1, 0, 0, 1, 0, 0),
    (1, 0, 0, -1, -1, 0, 0, 0, 1, 0),
    (1, 1, -1, -1, -1, 0, 0, 0, 0, 1),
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


DEGREES = (2, 2, 2, 2, 1)


def audit(path):
    certificate = json.loads(path.read_text())
    assert certificate["shape"] in ("41", "32")
    shape32 = certificate["shape"] == "32"
    count = 5 if shape32 else 4
    dimension = 10 + count
    zero = (0,) * dimension
    one = {zero: 1}
    variables = [
        {tuple(int(i == j) for i in range(dimension)): 1} for j in range(dimension)
    ]

    if shape32:
        pairs = list(combinations(range(5), 2))
        z = [
            total(scale(variables[10 + i], b[k]) for i, b in enumerate(EMBEDDING))
            for k in range(10)
        ]
        assert z[5:] == variables[10:]
        assert all(not total(z[k] for k, pair in enumerate(pairs) if i in pair) for i in range(5))

        def images(sigma):
            return [pairs.index(tuple(sorted((sigma[i], sigma[j])))) for i, j in pairs]
    else:
        z = variables[10:] + [{}]

        def images(sigma):
            return sigma

    # Use twice each Gram inner product to maintain integer coefficients.
    gram2 = [
        [total((multiply(variables[2 * i], variables[2 * j + 1]),
                multiply(variables[2 * i + 1], variables[2 * j])))
         for j in range(5)] for i in range(5)
    ]
    norm = inner(z, z)
    gap2 = total(
        multiply(
            multiplied((gram2[i][j] for i, j in enumerate(sigma)), one),
            total((norm, scale(inner(z, [z[j] for j in images(sigma)]), -1))),
        )
        for sigma in permutations(range(5))
    )
    principal = total(
        multiplied((gram2[i][j] for i, j in enumerate(sigma)), one)
        for sigma in permutations(range(4))
    )
    # The candidate generator uses 2*gap and complex section scale 2^16.
    # Here the nine Gram factors already contribute a scale of 2^9.
    target = scale(multiply(gap2, principal), 2**8)

    assert len(certificate["blocks"]) == len(certificate["triangles"])
    polynomial = defaultdict(int)
    sizes = []
    for block, triangle in zip(certificate["blocks"], certificate["triangles"]):
        weight = block["weight"]
        assert type(weight) is int and weight in (1, 3, 5, 7, 9)
        features = []
        conjugates = []
        for terms in block["features"]:
            feature, conjugate = {}, {}
            for a, j, c in terms:
                assert type(c) is int and c and type(j) is int and 0 <= j < count
                assert len(a) == 5 and all(type(v) is int and 0 <= v <= d for v, d in zip(a, DEGREES))
                assert 2 * sum(a) - 9 == weight
                e = tuple(k for v, d in zip(a, DEGREES) for k in (v, d - v))
                reflected = tuple(k for v,d in zip(a, DEGREES) for k in (d - v, v))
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

    # Expand the action of the full stabilizer independently on the five columns.
    expanded = defaultdict(int)
    order = 0
    for tail in permutations(range(4)):
        sigma = (*tail, 4)
        order += 1
        representation = [z[i] for i in images(sigma)]
        representation = representation[5:] if shape32 else representation[:4]
        products = {
            (i, j): multiply(representation[i], representation[j])
            for i, j in combinations_with_replacement(range(count), 2)
        }
        for exponent, coefficient in clean(polynomial).items():
            geometry = [0] * 10
            for i, j in enumerate(sigma):
                geometry[2*j:2*j+2] = exponent[2*i:2*i+2]
            indices = tuple(i for i, d in enumerate(exponent[10:]) for _ in range(d))
            for repr_exp, c in products[indices].items():
                expanded[tuple(geometry) + repr_exp[10:]] += c * coefficient
    denominator = certificate["denominator"]
    assert type(denominator) is int and denominator > 0
    assert clean(expanded) == scale(target, order * denominator)
    print(path.name, sizes, len(target), denominator, "positive definite; full-variable expansion agrees")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", type=Path)
    args = parser.parse_args()
    paths = args.paths or sorted(Path(__file__).resolve().parent.glob("frequency-gram-*.json"))
    assert paths
    for path in paths:
        audit(path)
