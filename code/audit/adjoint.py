"""Check G26 via the pairings directly, including nonhomogeneous functionals.
Use the covering ring R/n^5; neither the ideal J nor its basis must be computed.
"""
from collections import Counter
from pathlib import Path
import json


def rank(columns):
    basis={}
    for col in columns:
        while col:
            lead=col.bit_length()
            if lead not in basis:
                basis[lead]=col
                break
            col^=basis[lead]
    return len(basis)


def test(d=4):
    exponents=[(i,t-i) for t in range(d+1) for i in range(t+1)]
    size=len(exponents)
    index={a:i for i,a in enumerate(exponents)}
    def build(power):
        return [[(k,j) for j,(u,v) in enumerate(exponents)
                 if (k:=index.get((i+power*u,l+power*v))) is not None]
                for i,l in exponents]
    def evaluate(mask,table):
        return [sum(((mask>>i)&1)<<j for i,j in row) for row in table]+[0]
    # Coefficients of y -> Lambda(x*y) and y -> Lambda(x*y^2)
    # for each monomial x, with zero rows for terms above the cutoff.
    B,E=build(1),build(2)
    shifts=[tuple(index.get(pos,-1) for pos in
                  ((i+1,j),(i,j+1),(i+2,j),(i+1,j+1))) for i,j in exponents]
    counts=Counter()
    for f in range(2,1<<size):
        b=evaluate(f,B)
        e=evaluate(f,E)
        ell=rank(b)
        assert ell>=2
        system=[]
        for i,(u,v,uu,uv) in enumerate(shifts):
            system.extend([
                b[i]^e[uu]^e[uv]^(e[i]<<size),
                b[uu]^b[uv]^(b[u]<<size),
                b[uu]^b[uv]^((b[u]^b[v])<<size)])
        assert rank(system)==2*ell-1
        counts[ell]+=1
    return dict(total=sum(counts.values()),through_degree=d,by_dimension=counts)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    results=test()
    print(results)
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n','utf8')
