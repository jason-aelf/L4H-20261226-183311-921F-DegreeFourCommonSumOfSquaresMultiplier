"""Re-expand the saved three-axis Gram identities with exact arithmetic."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path

EMBEDDING_32 = (
    (0,1,-1,0,-1,1,0,0,0,0),
    (0,1,0,-1,-1,0,1,0,0,0),
    (1,0,-1,0,-1,0,0,1,0,0),
    (1,0,0,-1,-1,0,0,0,1,0),
    (1,1,-1,-1,-1,0,0,0,0,1),
)


def clean(poly):
    return {e:c for e,c in poly.items() if c}


def add_all(polys):
    result=defaultdict(int)
    for poly in polys:
        for e,c in poly.items():
            result[e]+=c
    return clean(result)


def scale(poly,t):
    return clean({e:t*c for e,c in poly.items()})


def multiply(left,right):
    result=defaultdict(int)
    for a,c in left.items():
        for b,d in right.items():
            result[tuple(i+j for i,j in zip(a,b))]+=c*d
    return clean(result)


def multiply_all(polys,one):
    result=one
    for poly in polys:
        result=multiply(result,poly)
    return result


def inner(left,right):
    return add_all(multiply(a,b) for a,b in zip(left,right))


def check_pd(matrix):
    matrix=[[Fraction(c) for c in row] for row in matrix]
    for i in range(len(matrix)):
        pivot=matrix[i][i]
        assert pivot>0
        for j in range(i+1,len(matrix)):
            for k in range(j,len(matrix)):
                matrix[j][k]-=matrix[i][j]*matrix[i][k]/pivot


def target_data(shape,omitted):
    count={"41":4,"32":5,"311":6,"221":5}[shape]
    dimension=6+count
    one={(0,)*dimension:1}
    variables=[{tuple(int(i==j) for i in range(dimension)):1} for j in range(dimension)]
    columns=[[one if i==j else {} for j in range(3)] for i in range(3)]
    columns.extend((variables[:3],variables[3:6]))
    gram=[[inner(a,b) for b in columns] for a in columns]
    if shape=="41":
        z=variables[6:]+[{}]

        def action(sigma):
            return [z[j] for j in sigma]
    else:
        pairs=list(combinations(range(5),2))
        if shape=="311":
            basis_vectors = [
                tuple(int(i==a)-int(i==4) for i in range(5)) for a in range(4)
            ]
            embedding = [
                tuple(basis_vectors[a][i]*basis_vectors[b][j]-
                      basis_vectors[a][j]*basis_vectors[b][i] for i,j in pairs)
                for a,b in combinations(range(4),2)
            ]
            incidence = lambda i,a,b: int(a==i)-int(b==i)
            free = [j for j,(_,b) in enumerate(pairs) if b<4]
        else:
            embedding=EMBEDDING_32
            incidence = lambda i,a,b: int(i in (a,b))
            free = list(range(5,10))
        z=[add_all(scale(variables[6+i],row[j]) for i,row in enumerate(embedding))
           for j in range(10)]
        assert [z[j] for j in free]==variables[6:]
        assert all(not add_all(scale(z[k],incidence(i,a,b)) for k,(a,b) in enumerate(pairs))
                   for i in range(5))

        def action(sigma):
            sign=(-1)**sum(a>b for a,b in combinations(sigma,2)) if shape=="221" else 1
            values=[]
            for a,b in pairs:
                i,j=sigma[a],sigma[b]
                value=z[pairs.index(tuple(sorted((i,j))))]
                values.append(scale(value,-sign if shape=="311" and i>j else sign))
            return values

    norm=inner(z,z)
    gap=add_all(
        multiply(
            multiply_all((gram[i][j] for i,j in enumerate(sigma)),one),
            add_all((norm,scale(inner(z,action(sigma)),-1))),
        )
        for sigma in permutations(range(5))
    )
    keep=[i for i in range(5) if i!=omitted]
    principal=add_all(multiply_all((gram[i][j] for i,j in zip(keep,sigma)),one)
                      for sigma in permutations(keep))
    return dimension,scale(multiply(principal,gap),2)


def audit(path):
    cert=json.loads(path.read_text())
    shape=cert["shape"]
    omitted=cert["omitted"]
    assert shape in ("41","32","311","221") and omitted in (0,4)
    dimension,target=target_data(shape,omitted)
    sizes=[]
    got=defaultdict(Fraction)
    assert len(cert["blocks"])==len(cert["triangles"])
    for block,triangle in zip(cert["blocks"],cert["triangles"]):
        features=[]
        parity=tuple(block["parity"])
        for description in block["features"]:
            feature={}
            for e,c,d in description:
                assert type(c) is int and c and type(d) is int and d>0
                assert len(e)==dimension and all(type(p) is int and p>=0 for p in e)
                assert sum(e[:3])==2 and sum(e[3:6])==2-int(omitted==4)
                assert sum(e[6:])==1 and tuple(e) not in feature
                assert tuple((e[i]+e[i+3])%2 for i in range(3))==parity
                feature[tuple(e)]=Fraction(c,d)
            assert feature
            features.append(feature)
        size=len(features)
        sizes.append(size)
        assert len(triangle)==size*(size+1)//2
        matrix=[[0]*size for _ in range(size)]
        for (i,j),value in zip(combinations_with_replacement(range(size),2),triangle):
            assert type(value) is int
            matrix[i][j]=matrix[j][i]=value
            for e,c in multiply(features[i],features[j]).items():
                got[e]+=value*c*(1 if i==j else 2)
        check_pd(matrix)
    denom=cert["denominator"]
    assert type(denom) is int and denom>0
    assert clean(got)==scale(target,denom)
    print(path.name,sizes,len(target),denom,"positive definite; exact expansion agrees")


if __name__=="__main__":
    paths=sorted(Path(__file__).resolve().parent.glob("gram-*.json"))
    assert paths
    for path in paths:
        audit(path)
