"""Audit N23 and N29 on the full 16-by-16 square via ordinary q series."""
from pathlib import Path
from math import gcd,isqrt
import json
import sys


def bits(v):
    while v:
        k=v&-v
        yield k.bit_length()-1
        v^=k


def check():
    here=Path(__file__).resolve().parent
    n=6*256-1
    mask=(2<<(13*n))-1
    c=[a*a for a in range(1,isqrt(13*n)+1) if gcd(a,6)==1]
    coef={}
    z=1
    for i in range(1,n+1):
        w=0
        for k in c:
            w ^= z<<k
        z=w&mask
        if gcd(i,6)==1:
            coef[i]=z
    # Each Hecke column from first principles. No assumption on height.
    H={}
    for p in [5,7,13]:
        H[p]={}
        for k,b in coef.items():
            f=0
            for a in range(1,k+1,2):
                c0=(b>>(a*p))&1
                if a%p==0:c0^=(b>>(a//p))&1
                f|=c0<<a
            out=0
            while f:
                j=(f&-f).bit_length()-1
                out|=1<<j
                f^=coef[j]&((2<<k)-1)
            H[p][k]=out
    def apply(f,p):
        v=0
        for j in bits(f):v^=H[p][j]
        return v
    fam={1}
    for j in range(1,n.bit_length()+1):
        for k in (1+4**j,1+3*2**j,3+2**j):
            if k<=n:fam.add(k)
    all_bad=set()
    special=set()
    for k in coef:
        f=1<<k
        if k%6==1:f=apply(f,5)
        if not apply(apply(f,13),7):special.add(k)
        if k%6==5:f=apply(apply(f,5),5)
        for p in (7,13,13,7):f=apply(f,p)
        if not f:all_bad.add(k)
    assert fam<=special<=all_bad
    target=json.loads((here.parent/'trace'/'level_proof.json').read_text('utf-8'))
    assert sorted(special-fam)==target['special']
    assert sorted(all_bad-fam)==target['exceptional']
    # Compare every entry to the separate rational construction.
    sys.path.insert(0,str(here.parent/'trace'))
    from level_ops import sequence
    total=0
    for p in H:
        for r in (1,5):
            for j,b in enumerate(sequence(p,r,256)):
                actual=sum(1<<(6*i+(p*r)%6) for i in bits(b))
                assert actual==H[p][6*j+r]
                total+=1
    return dict(max_k=n,q_cap=13*n,inputs=len(coef),tested_columns=total,
                families=len(fam),extra_special=sorted(special-fam),extra_combined=sorted(all_bad-fam))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    cert=check()
    print(cert)
    Path(__file__).with_suffix('.json').write_text(json.dumps(cert,indent=2)+'\n','utf-8')
