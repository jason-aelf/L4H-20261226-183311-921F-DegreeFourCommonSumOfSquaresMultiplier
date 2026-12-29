"""Independent exact re-expansion and fraction-free Sylvester audit."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from pathlib import Path
import json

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


def audit_representation():
    pairs = tuple(combinations(range(5), 2))
    tableaux = (
        (0, 1, 2, 3, 4),
        (0, 1, 2, 4, 3),
        (0, 2, 1, 3, 4),
        (0, 2, 1, 4, 3),
        (0, 3, 1, 4, 2),
    )
    polytabloids = []
    for a, b, c, d, _ in tableaux:
        positive = {tuple(sorted((b, d))), tuple(sorted((a, c)))}
        negative = {tuple(sorted((a, d))), tuple(sorted((b, c)))}
        polytabloids.append([int(S in positive) - int(S in negative) for S in pairs])
    assert all(sum(row[k] for k, pair in enumerate(pairs) if i in pair) == 0
               for row in polytabloids for i in range(5))
    minors_positive([[sum(a*b for a,b in zip(x,y)) for y in polytabloids] for x in polytabloids])
    incidence = [[int(i in S) for S in pairs] for i in range(5)]
    minors_positive([[sum(a*b for a,b in zip(x,y)) for y in incidence] for x in incidence])

    permutations3 = tuple(permutations(range(3)))
    for word in product(range(2), repeat=5):
        alternation = defaultdict(int)
        for permutation in permutations3:
            inversions = sum(a > b for a,b in combinations(permutation, 2))
            exchanged = tuple(word[i] for i in permutation) + word[3:]
            alternation[exchanged] += (-1)**inversions
        assert not clean(alternation)
    print("Incidence kernel is (3,2); rank-two alternation vanishes on all 32 tensor basis words.")


def audit(path):
    record = json.loads(path.read_text())
    spec = record["specification"]
    assert spec["n"] == 5 and spec["rank"] == 2 and spec["fixed"] == [[0,0],[4,0]]
    keep = tuple(spec["keep"])
    assert keep in ((0,1,2,3),(0,1,3,4))
    shape32 = spec.get("shape") == [3,2]
    d = 5 if shape32 else 4
    dimension = 6+d
    zero = (0,)*dimension
    one = {zero:1}
    variables = [{tuple(int(i==j) for i in range(dimension)):1} for j in range(dimension)]
    frames = [[one,{}],variables[0:2],variables[2:4],variables[4:6],[one,{}]]
    gram = [[inner(x,y) for y in frames] for x in frames]
    perms = tuple(permutations(range(5)))
    weights = [multiplied((gram[i][p[i]] for i in range(5)),one) for p in perms]
    permanent = total(weights)
    principal = total(multiplied((gram[i][k] for i,k in zip(keep,p)),one) for p in permutations(keep))
    if shape32:
        pairs = tuple(combinations(range(5),2))
        assert all(sum(row[k] for k,p in enumerate(pairs) if i in p)==0
                   for row in EMBEDDING for i in range(5))
        assert all(row[5:]==tuple(int(i==j) for j in range(5)) for i,row in enumerate(EMBEDDING))
        z = [total(scale(variables[6+i],r[k]) for i,r in enumerate(EMBEDDING)) for k in range(10)]
        images = [[pairs.index(tuple(sorted((p[i],p[j])))) for i,j in pairs] for p in perms]
    else:
        # Last coordinate zero; subtracting the mean is unnecessary because
        # the permutation gap annihilates the constant vector.
        z = variables[6:] + [{}]
        images = perms
    # Expand directly from per(A)||z||² - sum_g weight_g <z,gz>.
    norm = inner(z,z)
    signed_terms = [multiply(w,inner(z,[z[k] for k in image])) for w,image in zip(weights,images)]
    target = scale(multiply(principal,total((multiply(permanent,norm),scale(total(signed_terms),-1)))),2)

    # Construct the monomial ordering independently: each free column
    # expands in descending exponent of its first row, then z index.
    groups = defaultdict(list)
    degrees = [2 if i in keep else 1 for i in (1,2,3)]
    for a,b,c,k in product(*(range(t,-1,-1) for t in degrees),range(d)):
        exponent = (a,degrees[0]-a,b,degrees[1]-b,c,degrees[2]-c) + tuple(int(i==k) for i in range(d))
        parity = (sum(exponent[:6:2])%2,sum(exponent[1:6:2])%2)
        groups[parity].append(exponent)
    accumulated = defaultdict(Fraction)
    sizes = []
    for parity, forms, entries in zip(groups,record["forms"],record["triangles"],strict=True):
        monomials = groups[parity]
        features = []
        for desc in forms:
            assert all(0<=j<len(monomials) and b!=0 for j,a,b in desc)
            assert len({j for j,a,b in desc})==len(desc)
            features.append({monomials[j]: Fraction(a,b) for j,a,b in desc})
        size = len(features)
        sizes.append(size)
        assert len(entries) == size*(size+1)//2
        matrix = [[0]*size for _ in range(size)]
        it = iter(entries)
        for i,f in enumerate(features):
            for j in range(i,size):
                v = next(it)
                assert type(v) is int
                matrix[i][j]=matrix[j][i]=v
                for monomial,coeff in multiply(f,features[j]).items():
                    accumulated[monomial] += coeff*v*(1 if i==j else 2)
        minors_positive(matrix)
    denominator = record["denominator"]
    assert type(denominator) is int and denominator>0
    assert clean(accumulated)==scale(target,denominator)
    print(path.name, sizes, len(target), denominator, "all leading minors positive; expansion agrees")


if __name__ == "__main__":
    audit_representation()
    for file in sorted(Path(__file__).parent.glob("5-2-fixed04*gram.json")):
        audit(file)
