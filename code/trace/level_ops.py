"""Rational Hecke matrices on the level-9 eta subspace."""
from functools import lru_cache
from math import isqrt
from itertools import product
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
if str(here) not in sys.path:sys.path.insert(0,str(here))
from nine import bits, xor, theta_powers, split
from eta_axes import Action, Band, symbols


def multiply(a,b,mask):
    if a.bit_count()>b.bit_count():a,b=b,a
    return xor(b<<j for j in bits(a))&mask


@lru_cache(None)
def equation(p):
    """Identify the one-dimensional kernel by the classical modular polynomial."""
    d=p+1
    cap=4*(d+1)**2
    mask=(2<<cap)-1
    L=[]
    for a in (1,p):
        delta=sum(1<<(a*j*j) for j in range(1,isqrt(cap//a)+1,2))
        powers=[1]
        for _ in range(d):powers.append(multiply(powers[-1],delta,mask))
        L.append(powers)
    piv={}
    rel=[]
    for i,j in product(range(d+1),repeat=2):
        f=multiply(L[0][i],L[1][j],mask)
        v=1<<(i*(d+1)+j)
        while f:
            h=f.bit_length()-1
            if h in piv:
                a,b=piv[h]
                f^=a
                v^=b
            else:
                piv[h]=f,v
                break
        else:
            rel.append(v)
    assert len(rel)==1
    D=[divmod(i,d+1) for i in bits(rel[0])]
    den=tuple((i,d-j) for i,j in D)
    assert [i for i,j in den if j==0]==[0]
    return den


def shift(k):
    return split(2*(k//6)+1)


def initial(p,r):
    cutoff=p+1
    K=range(r,r+6*cutoff,6)
    rr=p*r%6
    kk=max(K)
    P=theta_powers(set(K)|set(range(rr,kk+1,6)),kk*p)
    def cf(k,t):
        return (P[k]>>((t-k)//24))&1 if t>=k and not (t-k)%24 else 0
    out=[]
    for k in K:
        z=0
        for t in range(k*p%24,k+1,24):
            h=cf(k,p*t)^(cf(k,t//p) if t%p==0 else 0)
            h^=sum(cf(j,t) for j in bits(z))&1
            z^=h<<t
        out.append(sum(1<<(j//6) for j in bits(z)))
    return out


@lru_cache(None)
def rational(p,r):
    den=equation(p)
    out=initial(p,r)
    num=tuple((j,k) for k in range(p+1)
              for j in bits(xor(out[k-b]<<a for a,b in den if k>=b)))
    return num,den


@lru_cache(None)
def take(z,den,b,c):
    out=set()
    for i,j in z:
        for r,s in den:
            if (i+r)%2==b and (j+s)%2==c:
                key=((i+r)//2,(j+s)//2)
                if key in out:out.remove(key)
                else:out.add(key)
    return tuple(sorted(out))


@lru_cache(None)
def step(z,den,x):
    i,j,a,b=((x>>s)&1 for s in range(4))
    return take(take(z,den,a,i),den,b,j)


def entry(p,r,i,j,a,b):
    z,d=rational(p,r)
    while i|j|a|b:
        z=step(z,d,(i&1)+2*(j&1)+4*(a&1)+8*(b&1))
        i,j,a,b=i//2,j//2,a//2,b//2
    return int((0,0) in z)


def reduction(p,r):
    num,den=rational(p,r)
    h=1 if p!=5 else 2 if r==1 else 0
    V=[(num,h,False)]
    seen=set(V)
    for z,c,t in V:
        if c>0 or c==0 and t:assert (0,0) not in z
        for x in symbols:
            z1=step(z,den,x)
            if z1:
                i,j,a,b=((x>>s)&1 for s in range(4))
                v=c+a+b-i-j
                w=z1,v//2,t or bool(v&1)
                if w not in seen:
                    V.append(w)
                    seen.add(w)
    return len(V)


@lru_cache(None)
def mat(p,r,s):
    num,den=rational(p,r)
    h=1 if p!=5 else 2 if r==1 else 0
    states=[(num,h+2*s)]
    pos={states[0]:0}
    W=[[] for _ in symbols]
    b=0
    for j,(z,c) in enumerate(states):
        if c==0 and (0,0) in z:b|=1<<j
        for x in symbols:
            i,k,a,l=[(x>>t)&1 for t in range(4)]
            v=c+a+l-i-k
            u=step(z,den,x) if v%2==0 else ()
            y=u,v//2
            if u and y not in pos:
                pos[y]=len(states)
                states.append(y)
            W[x].append(1<<pos[y] if u else 0)
    return Action(1,W,b,len(states)).rev().reduce().rev()


def op(p,r,depth):
    return Band(*(mat(p,r,s) for s in range(depth)))


def sequence(p,r,n):
    num,den=rational(p,r)
    A=[0]*n
    for a,b in num:
        if b<n:A[b]^=1<<a
    for k in range(n):
        A[k]^=xor(A[k-b]<<a for a,b in den if 0<b<=k)
        assert A[k].bit_length()<=k+1
    return A


def height(k):
    i,j=split(2*k+1)
    return i+j
