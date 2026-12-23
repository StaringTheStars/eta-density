"""Exact prime density of an odd polynomial in Delta over F2, and the four
multiples-of-three eta densities for any odd exponent. Standard library only.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse
import sys
import json
here=Path(__file__).resolve().parent
for path in [here,here.parent/'bias']:
    if str(path) not in sys.path:sys.path.insert(0,str(path))

from hecke import apply, bits, matrices, powers, split
from qseries import convert
from coordinate import change
from density import Calculator


def axes(f):
    """If the table vanishes on v*w, decompose into v=0 and w=0 traces."""
    h=max((i+j for i,j in f),default=0)
    z=0
    a=0
    for r in range(h+1):
        b=f.get((0,r),0) if r else 0
        if any(f.get((i,r-i),0)!=b for i in range(r)):
            return None
        z|=(1<<(2*r+1))*b
        a|=(1<<(2*r+1))*(b^f.get((r,0),0))
    return a,z


@lru_cache(maxsize=8192)
def average(mask,odd):
    """Sign average of the functional given by mask on L_e, e random."""
    grid=1<<((2*(mask.bit_length()+1)).bit_length())
    s=0
    a,b=0,2
    for e in range(grid):
        if not odd or e%2:
            s+=1-2*((a&mask).bit_count()%2)
        a,b=b,a^(b<<1)
    return Fraction(s,grid//(1+int(odd)))


def one(f,r,details=False):
    # Parities x^i y^j determine the mod 8 group coset.
    assert r in (1,3,5,7)
    a=(r>>1)&1
    b=(r>>2)&1
    f={(i//2,j//2):1 for (i,j),v in f.items() if i%2==a and j%2==b and v&1}
    if r==1:
        c=Calculator(f)
        v=c.density()
        return (v,c.l,c.r) if details else v
    if r==7:
        h=max((i+j for i,j in f),default=0)
        m=sum(1<<(k+1) for k in range(h+1) if f.get((0,k),0))
        if any(f.get((i,k-i),0)!=f.get((0,k),0) for k in range(h+1) for i in range(k+1)):
            return Fraction(1,8)
        return (1-average(m,False))/8
    if r==5:f={(j,i):1 for i,j in f}
    a=axes(f)
    if a is None:return Fraction(1,8)
    return (1-average(a[0],True)*average(a[1],True))/8


class Basis:
    def __init__(self,n):
        self.n=n
        self.X,self.Y=powers(n)
        def transpose(P):
            t=[0]*(n+1)
            for k in range(1,n+1,2):
                for d in bits(P[k]):t[d]|=1<<k
            return t
        X,Y=map(transpose,(self.X,self.Y))
        self.full={}
        v=2
        j=0
        while v:
            i=0
            w=v
            while w:
                self.full[i,j]=w
                w=apply(w,X)
                i+=1
            v=apply(v,Y)
            j+=1
    def hecke(self,z,p):
        if p==1:return z
        if p in (3,5):return apply(z,self.X if p==3 else self.Y)
        # Use the q definition. Strict degree decrease suffices to convert back.
        n=z.bit_length()-1
        if n<0:return 0
        series=convert(z,n*p,True)
        out=0
        for j in range(1,n+1,2):
            c=(series>>(p*j))&1
            if j%p==0:c^=(series>>(j//p))&1
            out|=c<<j
        return convert(out,n)

    def functional(self,z):
        assert z.bit_length()<=self.n+1
        return change({ij:1 for ij,row in self.full.items() if (row&z).bit_count()%2})

    def density(self,z):
        f=self.functional(z)
        return sum(one(f,r) for r in (1,3,5,7))

    def eta(self,k):
        assert 1<=k<=self.n and k%2
        def term(a):
            g=(k*a)%8
            return one(self.functional(self.hecke(1<<k,a)),g)
        d=[term(a) for a in (1,3,5,7)]
        return d,[sum(d),sum(d[:2]),d[0],d[0]]


def table():
    klist=[1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,35,37,39,41,45,47,49,65,67,
           69,71,73,85,87,129,133,139,143,259]
    B=Basis(511)
    rows_by_code=matrices(511)[0]
    assert B.full=={split(k):rows_by_code[k] for k in range(1,512,2)}
    rows={}
    for k in klist:
        vals,t=B.eta(k)
        rows[k]=list(map(str,vals+t))
    for k,x in [(7,80),(13,80),(19,80),(21,80),(25,64),(35,80),(41,64),(67,56),(49,65),(73,63)]:
        assert Fraction(rows[k][4])==Fraction(x,128)
    # Known first rows from CMM Theorem E and its j=1 qualifications.
    for j in range(1,5):
        for k,tot in [((2*4**j+1)//3,Fraction(1,2**j)),(2*4**j+1,Fraction(3,2**(j+2))),(4**j+1,Fraction(3,2**(j+1)))]:
            if k<=B.n:
                if j==1 and k in (3,5):tot=Fraction(1,4)
                assert B.eta(k)[1][0]==tot
    return rows


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    parser=argparse.ArgumentParser()
    parser.add_argument('--powers',type=int,nargs='+',help='D exponents to add in F_2')
    parser.add_argument('--eta',type=int,nargs='+',help='odd positive k for the four eta densities')
    args=parser.parse_args()
    if args.powers or args.eta:
        inp=(args.powers or [])+(args.eta or [])
        if not all(k>0 and k%2 for k in inp):
            parser.error('Provide only positive odd exponents.')
        B=Basis(max(inp))
        if args.powers:
            z=0
            for k in args.powers:z^=1<<k
            print('prime density',B.density(z))
        if args.eta:
            for k in args.eta:
                print(k,'D(3k) D(6k) D(12k) D(24k)',*B.eta(k)[1])
    else:
        rows=table()
        for k,row in rows.items():print(k,*row)
        Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n','utf8')
