"""Replay the exact standard Specht crossed-coefficient obstruction."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
import json
from pathlib import Path

DEGREES = (2, 2, 2, 1, 1)
KEEP = (0, 1, 2, 4)
BRANCH = (0, 1, 2, 3)
J = (0, 1, 2)
DIMENSION = 4


def mul(left, right):
    result = defaultdict(int)
    for exponent_a, value_a in left.items():
        for exponent_b, value_b in right.items():
            power = tuple(i + j for i, j in zip(exponent_a, exponent_b))
            result[power] += value_a * value_b
    return {power: value for power, value in result.items() if value}

def reduction(rows, columns):
    """Return pivot-indexed reduced rows and a basis of their common kernel."""
    echelon = {}
    for row in rows:
        w = {i: Fraction(c) for i,c in row.items() if c}
        for pivot, r in sorted(echelon.items()):
            if pivot in w:
                factor = w[pivot]
                for i,c in r.items():
                    w[i] = w.get(i, 0) - factor*c
                    if not w[i]:
                        del w[i]
        if w:
            pivot = min(w)
            divisor = w[pivot]
            w = {i:c/divisor for i,c in w.items()}
            for r in echelon.values():
                if pivot in r:
                    factor = r[pivot]
                    for i,c in w.items():
                        r[i] = r.get(i, 0) - factor*c
                        if not r[i]:
                            del r[i]
            echelon[pivot] = w
    kernel = []
    for i in range(columns):
        if i not in echelon:
            kernel.append({i: Fraction(1)} | {p: -r[i] for p,r in echelon.items() if i in r})
    return echelon, kernel


def evaluate(exponent, point):
    value = 1
    for p, t in zip(exponent, point):
        value *= t**p
        if not value:
            break
    return value


def differentiate(exponent, point, indices):
    e = list(exponent)
    coefficient = 1
    for i in indices:
        if not e[i]:
            return 0
        coefficient *= e[i]
        e[i] -= 1
    return coefficient * evaluate(e,point)


def hessian(polynomial, point):
    return [{
        j:sum(c*differentiate(e,point,(i,j)) for e,c in polynomial.items())
        for j in range(len(point))
    } for i in range(len(point))]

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


def restrictions(monomials, degrees, frames, count):
    expansions = [list(real_expansion(a, degrees, (j,), count)) for a,j in monomials]
    rows = []
    for imaginary in (False, True):
        parts = [real_part(f, imaginary) for f in expansions]
        for point, kernel in frames:
            rows.append({
                i: sum(c * evaluate(e,point) for e,c in f.items())
                for i,f in enumerate(parts)
            })
            gradients = [
                [sum(c * differentiate(e,point,(j,)) for e,c in f.items()) for j in range(len(point))]
                for f in parts
            ]
            for direction in kernel:
                rows.append({i:sum(c * g[j] for j,c in direction.items())
                             for i,g in enumerate(gradients)})
    return rows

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

    z = variables[8:] + [{}]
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
        diff = add_all(norms[i][j] for i,j in enumerate(sigma))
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

def face_points(real_target):
    for bits in product((0, 1), repeat=4):
        if not any(bits):
            continue
        point = tuple(c for b in bits for c in (1 - b, b)) + bits
        assert not sum(c * evaluate(e, point) for e, c in real_target.items())
        _, kernel = reduction(hessian(real_target, point), len(point))
        yield point, kernel


def frequency_features(real_target):
    frames = list(face_points(real_target))
    for weight in range(4, 9):
        monomials = [
            (powers[:4], index)
            for powers in product(*(range(degree + 1) for degree in DEGREES))
            if sum(powers) == weight
            for index in range(DIMENSION)
        ]
        rows = restrictions(monomials, DEGREES[:4], frames, DIMENSION)
        _, features = reduction(rows, len(monomials))
        yield weight, monomials, features


def gram_columns(monomials, features):
    for i, j in combinations_with_replacement(range(len(features)), 2):
        coefficients = defaultdict(Fraction)
        for a, c in features[i].items():
            powers_a, index_a = monomials[a]
            for b, d in features[j].items():
                powers_b, index_b = monomials[b]
                index = tuple(sorted((index_a, index_b)))
                power = tuple(x + degree - y for x, y, degree in
                              zip(powers_a, powers_b, DEGREES))
                coefficients[power, index] += c * d
                if i != j:
                    reflected = tuple(2 * degree - x for x, degree in zip(power, DEGREES))
                    coefficients[reflected, index] += c * d
        yield {entry: value for entry, value in coefficients.items() if value}

def main():
    real_target = target(False)
    rhs = target(True)
    output_degrees = tuple(2 * degree for degree in DEGREES[:4])
    reconstructed = add_all(
        {exponent: coefficient * weight for exponent, weight in real_part(
            real_expansion(powers, output_degrees, index, DIMENSION)
        ).items()} for (powers, index), coefficient in rhs.items()
    )
    assert reconstructed == {e: 256 * c for e, c in real_target.items()}
    records = json.loads(Path(__file__).with_name("functional.json").read_text())
    witness = {(tuple(a), tuple(z)): c for a, z, c in records}
    assert len(witness) == len(records) == 282
    assert all(type(value) is int and value for value in witness.values())
    total = 0
    dimensions = []
    for weight, monomials, features in frequency_features(real_target):
        dimensions.append(len(features))
        print(f"frequency {2 * weight - 8}: {len(features)} kernel features")
        for column in gram_columns(monomials, features):
            assert sum(witness.get(e, 0) * c for e, c in column.items()) == 0
            total += 1
    assert dimensions == [58, 42, 13, 1, 0]
    assert total == 2706
    separation = sum(rhs.get(e, 0) * c for e, c in witness.items())
    assert separation == 110592
    print(f"{len(witness)} coefficients annihilate all {total} Gram columns")
    print(f"Value on crossed target: {separation}")


if __name__ == "__main__":
    main()
