"""Direct truncated 2 by 2 matrices for the constructive lifting argument.
Uses no formal even-coordinate recurrence and no conjecture on the image.
"""
import json
import random
from pathlib import Path

N=10
limit=2*N+4
stride=2*limit
mask=sum(1<<(i+stride*j) for i in range(limit) for j in range(limit-i))


def mul(x,y):
    if x.bit_count()>y.bit_count():return mul(y,x)
    v=0
    while x:
        z=x&-x
        x^=z
        v^=y<<(z.bit_length()-1)
    return v&mask


def mm(*seq):
    a,b,c,d=seq[0]
    for e,f,g,h in seq[1:]:
        a,b,c,d=mul(a,e)^mul(b,g),mul(a,f)^mul(b,h),mul(c,e)^mul(d,g),mul(c,f)^mul(d,h)
    return (a,b,c,d)


def inv(M):
    a,b,c,d=M
    assert mul(a,d)^mul(b,c)==1
    return d,b,c,a


def tr(M):
    return M[0]^M[3]


def comm(A,B):
    return mm(A,B,inv(A),inv(B))


def conj(A,B):
    return mm(A,B,inv(A))


X=2
Y=1<<stride
u=4
v=1<<(2*stride)
w=u^v
A=0,1,1,X
C=1,X^Y,0,1
B=mm(C,A,C)
I=1,0,0,1
K0=comm(A,B)
tr3=mul(X,mul(v,w))
tr7=mul(X,mul(Y,w))


def S(K):
    return mm(conj(A,K),inv(conj(B,K)))


def check():
    rng=random.Random(303271)
    seeds=[comm(A,K0),comm(B,K0)]
    candidates=seeds
    out=[]
    for n in range(1,N+1):
        basis={}
        cutoff3=sum(1<<(i+stride*j) for i in range(2*n+4) for j in range(2*n+4-i))
        cutoff7=sum(1<<(i+stride*j) for i in range(2*n+3) for j in range(2*n+3-i))
        mon=[1<<(2*i+2*stride*(n-1-i)) for i in range(n)]
        targets=[mul(tr3,p) for p in mon]
        what={0:0}
        for i,t in enumerate(targets):
            what.update({a^t:b^(1<<i) for a,b in what.items()})
        def labels(K):
            ad=(tr(mm(K,A))^X)&cutoff3
            bd=(tr(mm(K,B))^X)&cutoff3
            return (what[ad^bd]<<n)^what[ad]
        for K in candidates:
            t=labels(K)
            while t:
                j=t.bit_length()-1
                if j not in basis:
                    basis[j]=K
                    break
                K=mm(K,basis[j])
                t=labels(K)
                assert t<1<<j
        assert len(basis)==2*n
        for j in range(2*n):
            K=basis[j]
            t=labels(K)^(1<<j)
            while t:
                K=mm(K,basis[t.bit_length()-1])
                t=labels(K)^(1<<j)
            basis[j]=K
        samples=0
        for j,K in sorted(basis.items()):
            assert labels(K)==1<<j
            inv(K)
            for _ in range(5):
                words=[rng.choice([A,B,inv(A),inv(B)]) for _ in range(12)]
                H=mm(*words)
                if j<n:
                    for g in [mm(A,H),mm(B,H)]:
                        assert (tr(mm(K,g))^tr(g))&cutoff3==targets[j]
                        samples+=1
                else:
                    assert (tr(mm(C,K,H))^tr(mm(C,H)))&cutoff7==mul(tr7,mon[j-n])
                    samples+=1
        out.append(dict(layer=n,rank=len(basis),checks=samples))
        seeds=[S(z) for z in seeds]
        candidates=seeds.copy()
        for j in range(n,2*n):
            t=comm(A,basis[j])
            candidates.extend((comm(A,t),comm(B,t)))
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    data=check()
    print(data[-1],sum(row['checks'] for row in data))
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n','utf-8')
