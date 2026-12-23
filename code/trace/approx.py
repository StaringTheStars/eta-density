"""Certified additive or relative approximations to D(n) in time polynomial in
bit_length(n) and requested bits. Uses the standard library only.
"""
from __future__ import annotations

from fractions import Fraction as F
import argparse
import json
from pathlib import Path
from nine import Basis,Level,J

c={1:(F(1,2),F(1,4),F(1,8),F(1,8)),
   9:(F(1,2),F(1,4),F(1,8),F(1,16),F(1,16))}
group={1:3,9:1}
needed={1:(4,2,1,1),9:(8,4,2,1,1)}
terms={1:(1,3,5,7),9:J}
edge={1:{7,13,19,21,25,35,41,67,15,23,27,87,259,29,37,39,45,47,69,85,133,31,71,143},
      9:{23,29,31,37,41,43,47,53,55,59,61,71,73,77,79,83,85,
         89,91,95,101,103,107,109,113,115,119,121,125,127,133,137,139,143,
         197,199,203,205,209,211,215,253,263,389,397,401,415,431,775}}


def parts(n):
    if not isinstance(n,int) or n<=0:raise ValueError('n must be positive')
    a=(n&-n).bit_length()-1
    w=n>>a
    return (1,w//3,a) if w%3==0 else (9,w,a)


def logfloor(z):
    return z.bit_length()-1 if z>1 else 0


def count(L,M):
    if M<1:return 0
    if L==1:
        return 1+logfloor(M-1)+max(0,logfloor((3*M-1)//2)//2-1)
    return (1+logfloor(M-1)//2+logfloor((M-1)//3)
            +logfloor(M-3)-(M>=5)-(M>=7))


def families(L,j):
    if L==1:
        z=(2*4**j+1)//3
        b=F(1,1<<j)
        d=F(1,4) if j==1 else b
        yield z,(d,d,b/2,b/2)
        yield 3*z,(3*b/4,3*b/4,b/4,b/4)
        yield 4**j+1,(F(1,4) if j==1 else 3*b/2,b/2,b/2,b/2)
        return
    for i,k in enumerate((1+4**j,1+3*(1<<j),3+(1<<j))):
        d=j if not i else (j+1)//2
        b=F(1,1<<(d+2))
        if not i:
            good=() if j==1 else (5,13) if j==2 else (5,13,17)
        elif j<=2:good=()
        elif j==3:good=(5,7)
        elif j==4:good=(7,13)
        elif j&1:good=(5,7,11)
        else:good=(7,13,19)
        yield k,tuple(b*(1+2*sum(m in good for m in J[:r])) for r in needed[9])


def family(L,k):
    if k==1:return (F(0),)*len(c[L])
    def exponent(x):
        return x.bit_length()-1 if x>=2 and not x&(x-1) else 0
    if L==1:
        r=exponent(k-1)
        j=exponent((3*k-1)//2)
        if r==1:q=1
        elif r:q=r//2
        elif k%2 and j>=2 and j%2==0:q=j//2
        else:return None
    else:
        r=exponent(k-1)
        if r and r%2==0:q=r//2
        elif (k-1)%3==0 and exponent((k-1)//3):q=exponent((k-1)//3)
        elif exponent(k-3):q=exponent(k-3)
        else:return None
    return next(v for w,v in families(L,q) if w==k)


def approx(n,b,relative=False):
    """Return (value, certified absolute radius). A zero radius means exact."""
    if not isinstance(b,int) or b<0:raise ValueError('number of bits must be nonnegative')
    L,k,a=parts(n)
    if a>=len(c[L]):return F(0),F(0)
    d=family(L,k)
    if d is not None:return d[a],F(0)
    if k not in edge[L]:
        v=c[L][a]
        if k%(8 if L==1 else 24) not in terms[L][:needed[L][a]]:
            return v,F(0)
        t=b+5*int(relative)
        if t<=(7 if L==1 else 8) or k>=(1+36*t*t if L==1 else 5+108*(t+2)**2):
            return v,F(1,1<<max(t,7 if L==1 else 8))
    H=(Basis if L==1 else Level)(k)
    return H.eta(k)[1][a],F(0)


def check():
    from level_proof import small
    assert set(small())==edge[9]
    assert len(edge[1])==24 and len(edge[9])==49
    out={}
    for L,limit in [(1,259),(9,775)]:
        assert not any(family(L,k) is not None for k in edge[L])
        base=Basis(limit) if L==1 else Level(limit)
        fac={1:family(L,1)}
        for j in range(1,33):
            for k,v in families(L,j):
                assert family(L,k)==v
                assert k not in fac or fac[k]==v
                fac[k]=v
        assert count(L,0)==0
        for k in range(1,65537):
            assert count(L,k)-count(L,k-1)==(k in fac)==(family(L,k) is not None)
        for k in range(1,limit+1,2):
            if L==9 and k%3==0:continue
            d=base.eta(k)[1]
            if k in fac:assert tuple(d)==fac[k],(L,k,d,fac[k])
            for a,t in enumerate(d):
                n=(k*group[L])<<a
                assert parts(n)==(L,k,a)
                if k not in edge[L]:
                    v,w=approx(n,2,True)
                    assert abs(t-v)<=w<=t/4
                assert bool(t)==(k>1)
        rows={k:tuple(base.eta(k)[1]) for k in sorted(edge[L])}
        cases={**rows,**fac}
        maxima=[]
        for a,z in enumerate(c[L]):
            big=max(r[a] for r in cases.values())
            assert big>z+F(1,128 if L==1 else 256)
            maxima.append((str(big),sorted((group[L]*k)<<a for k,r in cases.items() if r[a]==big)))
        out[L]={'maxima':maxima,
                'finite_corrections':[str(sum(r[a]-z for r in rows.values())) for a,z in enumerate(c[L])]}
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use python without -O')
    pa=argparse.ArgumentParser()
    pa.add_argument('n',type=int,nargs='*')
    pa.add_argument('--bits',type=int,default=8)
    pa.add_argument('--relative',action='store_true')
    ar=pa.parse_args()
    if ar.n:
        for n in ar.n:
            u,v=approx(n,ar.bits,ar.relative)
            print(f'D({n}) = {u}'+(f' +/- {v}' if v else ' exactly'))
    else:
        d=check()
        print(d)
        Path(__file__).with_suffix('.json').write_text(json.dumps(d,indent=2)+'\n','utf8')
