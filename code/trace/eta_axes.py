"""Multiplication of Cartier matrices in the Nicolas--Serre code.
No numeric bounds are imposed on the number of digit pairs in a word.
"""
from pathlib import Path
from functools import lru_cache
import json

from hecke import apply, interleave, matrices, take

here=Path(__file__).resolve().parent
digits=range(4)
symbols=range(16)


def bits(x):
    while x:
        k=x&-x
        yield k.bit_length()-1
        x^=k


def dot(a,b):
    return (a&b).bit_count()&1


def xor(w):
    s=0
    for x in w:s^=x
    return s


def move(M,v):
    return xor(M[i] for i in bits(v))


class Action:
    def __init__(self,alpha,trans,beta,r):
        self.a,self.W,self.b,self.r=alpha,trans,beta,r

    def __call__(self,i,j,a,b):
        v=self.a
        while i|j|a|b:
            z=(i&1)+2*(j&1)+4*(a&1)+8*(b&1)
            v=move(self.W[z],v)
            i,j,a,b=i//2,j//2,a//2,b//2
        return dot(v,self.b)

    def rev(self):
        out=[[0]*self.r for _ in symbols]
        for x,row in enumerate(self.W):
            for j,col in enumerate(row):
                for k in bits(col):
                    out[x][k]|=1<<j
        return Action(self.b,out,self.a,self.r)

    def reduce(self):
        return buildspan(self.a,lambda s,v:move(self.W[s],v),lambda v:dot(v,self.b))

    def pair(self,U):
        # first self, then U
        def mulseq(x,y):
            return sum(y<<(i*U.r) for i in bits(x))

        @lru_cache(None)
        def edge(s,i):
            j,k=divmod(i,U.r)
            return xor(mulseq(self.W[s%4+4*l][j],U.W[l+4*(s//4)][k]) for l in digits)
        init=mulseq(self.a,U.a)
        final=mulseq(self.b,U.b)
        c=buildspan(init,lambda s,v:xor(edge(s,i) for i in bits(v)),lambda v:dot(v,final))
        edge.cache_clear()
        return c.rev().reduce().rev()

    def __xor__(self,U):
        W=[p+[q<<self.r for q in t] for p,t in zip(self.W,U.W)]
        v=Action(self.a^(U.a<<self.r),W,self.b^(U.b<<self.r),self.r+U.r)
        return v.reduce().rev().reduce().rev()


def buildspan(start,step,read):
    rows=[]
    piv={}
    out=[[] for x in symbols]
    def add(x):
        c=0
        while x:
            r=x.bit_length()-1
            if r not in piv:
                piv[r]=(x,len(rows))
                c|=1<<len(rows)
                rows.append(x)
                break
            v,i=piv[r]
            c^=1<<i
            x^=v
        return c
    a=add(start)
    b=0
    for j,v in enumerate(rows):
        if read(v):b|=1<<j
        for s in symbols:
            out[s].append(add(step(s,v)))
    return Action(a,out,b,len(rows))


def hecke(p,t):
    states=[(take(((1,p),),p,1,1),1+2*t)]
    W=[[] for x in symbols]
    b=0
    for j,(z,c) in enumerate(states):
        if c==0 and (0,0) in z:b|=1<<j
        for x in symbols:
            i,k,a,l=[(x>>s)&1 for s in range(4)]
            h=c+a+l-i-k
            v=take(take(z,p,a,i),p,l,k)
            y=(v,h//2)
            keep=v and not h%2
            if keep and y not in states:states.append(y)
            W[x].append(1<<states.index(y) if keep else 0)
    return Action(1,W,b,len(states)).rev().reduce().rev()


class Band:
    def __init__(self,*ts):
        self.z=ts
    def pair(self,V):
        l=[]
        for k in range(len(self.z)):
            h=self.z[0].pair(V.z[k])
            for i in range(1,k+1):
                h=h^self.z[i].pair(V.z[k-i])
            l.append(h)
        return Band(*l)
    def __xor__(self,V):
        return Band(*(a^b for a,b in zip(self.z,V.z)))
    @property
    def size(self):
        return [t.r for t in self.z]


def operators(depth=2):
    x,y=(Band(*(hecke(p,t) for t in range(depth))) for p in (3,5))
    u=x.pair(x)
    v=y.pair(y)
    w=u^v
    a=u.pair(w)
    b=a.pair(v)
    return x,y,u,v,w,a,b

extra={15,23,27,29,31,37,39,45,47,69,71,85,87,133,143,259}
exception={7,13,19,21,25,35,41,67}
def split(k):
    a=b=0
    n=1
    while k>1:
        a+=(k>>1&1)*n
        b+=(k>>2&1)*n
        k>>=2
        n*=2
    return a,b


def basis(values):
    p={}
    for v in values:
        while v:
            i=v.bit_length()-1
            if i in p:v^=p[i]
            else:
                p[i]=v
                break
    for i in sorted(p):
        for j in p:
            if j>i and (p[j]>>i)&1:p[j]^=p[i]
    return tuple(sorted(p.values()))


def target():
    x,y,u,v,w,a,b=operators(3)
    x2=u.z[0]
    x4=x2.pair(x2)
    t=b.z[0]^b.z[1]^b.z[2]^x4.pair(x4).pair(v.z[0])
    return t,[s.size for s in (x,y,u,v,w,a,b)]


def fullcheck(t):
    bad={split(k) for k in extra|exception}
    assert max(max(t) for t in bad)<16
    @lru_cache(None)
    def step(rows,x):
        return basis(move(t.W[x+4*y],v) for v in rows for y in digits)

    states=[((t.a,),0,0,0,1)]
    seen=set(states)
    for row,i,j,s,h in states:
        if j:
            yes=any(dot(v,t.b) for v in row)
            want=(i,j) not in bad and (i!=0 or s!=1)
            assert yes==want,(i,j,s,yes,want,row)
        for x in digits:
            nr=step(row,x)
            ni=min(16,i+h*(x&1))
            nj=min(16,j+h*(x>>1))
            ns=min(2,s+(x>>1))
            a=(nr,ni,nj,ns,min(16,h<<1))
            if a not in seen:
                seen.add(a)
                states.append(a)
    return dict(rank=t.r,states=len(states),rows=len({v[0] for v in states}),
                maxdim=max(len(v[0]) for v in states))

def finite(t):
    N=511
    _,_,X,Y=matrices(N)
    op=apply
    out={1:[],3:[],5:[],7:[]}
    vals={}
    paired=0
    for k in range(1,N+1,2):
        i,j=split(k)
        # The highest total degree here is at most 30. Read alpha modulo 128.
        a=next(a for a in range(128) if pow(-3,a,512)==5)
        c,d=0,2
        for _ in range(a):c,d=d,c^(d<<1)
        assert c&127==42
        f=1<<k
        z=op(op(f,Y),Y)
        for q in range(1,i+j+1):
            f=op(f,X)
            if q%2==0 and (c>>(q//2))&1:z^=f
        z=op(op(z,X),Y)
        xz,yz=op(z,X),op(z,Y)
        zz=op(yz,X)
        for p,g in zip(out,[z,xz,yz,zz]):
            if not g:
                out[p].append(k)
        if k in extra:
            vals[k]=[p for p,g in zip(out,[z,xz,yz,zz]) if not g]
        for a in range(i+j-5):
            for drop in (6,8,10):
                b=i+j-drop-a
                if b>=0:
                    expected=(zz>>interleave(a,b))&1
                    assert expected==t(i,j,a,b)
                    paired+=1
        if not j and i+(i%2)>0 and (i+(i%2)).bit_count()>1:
            m=i+(i%2)
            if i-2*(m&-m)<4:
                assert i in (5,6,11)
                assert bool(zz)==(i==11)
    assert set(out[1])=={k for k in out[7] if k not in extra}
    assert set(out[7])-set(out[1])==extra
    assert set(out[3])-set(out[1])=={15,23,27,87,259}
    assert set(out[5])-set(out[1])=={15,23,29,37,39,45,47,69,85,133}
    return dict(extra=vals,special=out,entries=paired)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    t,sz=target()
    prop=fullcheck(t)
    sample=finite(t)
    print(prop,sample['extra'])
    out=dict(sizes=sz,proof=prop,finite=sample)
    here.joinpath('eta_axes.json').write_text(json.dumps(out,indent=2)+'\n','utf8')
