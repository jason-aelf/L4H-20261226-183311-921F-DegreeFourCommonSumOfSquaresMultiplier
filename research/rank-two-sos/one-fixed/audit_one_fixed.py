"""Check explicit Gram features using a direct, independent expansion."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path
from runpy import run_path
import sys

helpers = run_path(str(Path(__file__).resolve().parent.parent / "free-coordinates" / "independent-audit.py"))
EMBEDDING = helpers["EMBEDDING"]
clean, total, scale, multiply, multiplied, inner = (
    helpers[name] for name in ("clean", "total", "scale", "multiply", "multiplied", "inner")
)


def check_positive_definite(matrix):
    matrix = [[Fraction(c) for c in row] for row in matrix]
    for i in range(len(matrix)):
        pivot = matrix[i][i]
        assert pivot > 0
        for j in range(i + 1, len(matrix)):
            for k in range(j, len(matrix)):
                matrix[j][k] -= matrix[i][j] * matrix[i][k] / pivot


def audit(path):
    record = json.loads(path.read_text())
    assert record["shape"] in ("41", "32") and record["omitted"] in (3, 5)
    shape32 = record["shape"] == "32"
    keep = tuple(i for i in range(5) if i + 1 != record["omitted"])
    variables_z = 5 if shape32 else 4
    dimension = 8 + variables_z
    zero = (0,) * dimension
    one = {zero: 1}
    variables = [
        {tuple(int(i == j) for i in range(dimension)): 1} for j in range(dimension)
    ]
    frame = [variables[i:i + 2] for i in range(0, 8, 2)] + [[one, {}]]
    gram = [[inner(a, b) for b in frame] for a in frame]
    if shape32:
        pairs = tuple(combinations(range(5), 2))
        z = [
            total(scale(variables[8 + i], row[j]) for i, row in enumerate(EMBEDDING))
            for j in range(10)
        ]
        assert z[5:] == variables[8:]
        assert all(not total(z[j] for j, pair in enumerate(pairs) if i in pair) for i in range(5))

        def images(sigma):
            return [pairs.index(tuple(sorted((sigma[i], sigma[j])))) for i, j in pairs]
    else:
        z = variables[8:] + [{}]

        def images(sigma):
            return sigma

    def weight(indices, image):
        return multiplied((gram[i][j] for i, j in zip(indices, image)), one)

    norm = inner(z, z)
    target_gap = total(
        multiply(weight(range(5), sigma), total((norm, scale(inner(z, [z[j] for j in images(sigma)]), -1))))
        for sigma in permutations(range(5))
    )
    principal = total(weight(keep, sigma) for sigma in permutations(keep))
    target = scale(multiply(principal, target_gap), 2)

    assert len(record["blocks"]) == len(record["triangles"])
    plain = defaultdict(int)
    sizes = []
    for block, entries in zip(record["blocks"], record["triangles"]):
        features = []
        for terms in block["features"]:
            feature = {}
            for e, c in terms:
                assert type(c) is int and c and len(e) == dimension
                assert all(type(k) is int and k >= 0 for k in e)
                assert all(e[2 * i] + e[2 * i + 1] == 1 + int(i in keep) for i in range(4))
                assert sum(e[8:]) == 1 and tuple(e) not in feature
                feature[tuple(e)] = c
            features.append(feature)
        size = len(features)
        sizes.append(size)
        assert len(entries) == size * (size + 1) // 2
        matrix = [[0] * size for _ in range(size)]
        for (i, j), value in zip(combinations_with_replacement(range(size), 2), entries):
            assert type(value) is int
            matrix[i][j] = matrix[j][i] = value
            factor = value if i == j else 2 * value
            for e, coefficient in multiply(features[i], features[j]).items():
                plain[e] += factor * coefficient
        check_positive_definite(matrix)

    # Apply each group element to the entire expanded Gram polynomial.
    free = [i for i in range(4) if i + 1 != record["omitted"]]
    averaged_numerator = defaultdict(int)
    order = 0
    for choices in permutations(free):
        order += 1
        sigma = list(range(5))
        for i, j in zip(free, choices):
            sigma[i] = j
        repr_map = [z[i] for i in images(sigma)]
        repr_map = repr_map[5:] if shape32 else repr_map[:4]
        products = {
            (i, j): multiply(repr_map[i], repr_map[j])
            for i, j in combinations_with_replacement(range(variables_z), 2)
        }
        for e, coefficient in clean(plain).items():
            geometry = [0] * 8
            for i in range(4):
                geometry[2 * sigma[i]:2 * sigma[i] + 2] = e[2 * i:2 * i + 2]
            z_indices = tuple(i for i, d in enumerate(e[8:]) for _ in range(d))
            for z_exp, c in products[z_indices].items():
                averaged_numerator[tuple(geometry) + z_exp[8:]] += coefficient * c
    denominator = record["denominator"]
    assert type(denominator) is int and denominator > 0
    assert clean(averaged_numerator) == scale(target, order * denominator)
    print(path.name, sizes, len(target), denominator, "positive definite; exact expansion agrees")


if __name__ == "__main__":
    paths = [Path(arg) for arg in sys.argv[1:]] or sorted(Path(__file__).parent.glob("gram-*.json"))
    assert len(paths) == 4 if not sys.argv[1:] else paths
    for path in paths:
        audit(path)
