"""Finite checks for the rectangular expansion and its radical certificates."""
from pathlib import Path
from collections import deque
import itertools
import json
import sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'trace'))
from coordinate import scales
from leading import bands
from eta_axes import move, dot
from hecke import matrices, interleave


def tail(A,i,j,c,d,e,f):
 x=i+c;y=j+d
 w=move(A.W[5*e+10*f],A.a)
 for _ in range(4):
  z=(i&1)+2*(j&1)+4*(x&1)+8*(y&1)
  w=move(A.W[z],w)
  x,y,i,j=x//2,y//2,i//2,j//2
 return (x,y,0,0),w
def one(A,h):
 cols={}
 checked=0
 last=0
 todo=deque()
 for i,j,l,e,f in itertools.product(range(16),range(16),range(15),range(2),range(2)):
  for k in range(h,min(7,h+l)+1):
   c=-2*k+l+(k-h);d=k-l
   if not c+d==-h:raise AssertionError
   st,w=tail(A,i,j,c,d,e,f)
   ex=A(2*(i+16)+e,2*(j+16)+f,2*(i+c+16)+e,2*(j+d+16)+f)
   todo.append((st,w*2+ex))
 while todo:
  st,raw=todo.popleft()
  x,y,sa,sb=st
  row,v=raw>>1,raw&1
  if sa and sb:
   last+=1
   assert x>=0 and y>=0
   got=dot(move(A.W[4*x+8*y],row),A.b)
   assert got==v,(h,st,got,v)
  checked+=1
  tbl=cols.setdefault(st,{})
  while raw:
   if raw.bit_length() not in tbl:break
   raw^=tbl[raw.bit_length()]
  if not raw:continue
  tbl[raw.bit_length()]=raw
  for a,b in itertools.product(range(2),repeat=2):
   u,vv=x+a,y+b
   z=a+2*b+4*(u&1)+8*(vv&1)
   nw=move(A.W[z],row)
   todo.append(((u//2,vv//2,sa|a,sb|b),nw*2+v))
 return dict(h=h,checked=checked,terminals=last,rank=sum(len(q) for q in cols.values()))


def entry(F,a,b,k,l,e=0,f=0):
    i=a-2*k+l
    j=b+k-l
    assert min(i,j)>=0
    q=scales(16,-1)[(2*j)%16]
    return sum(F[k-r](2*a+e,2*b+f,2*i+2*r+e,2*j+f)
               for r in range(min(k,l)+1) if (q>>(2*r))&1)&1


def t7():
    inv=matrices(511)[1]
    code=interleave
    return [(i,j) for i in range(8) for j in range(8-i)
            if (inv[7]>>code(2*i+1,2*j+1))&1]


def possible(F,a,b,e,f,terms):
    D,E=a+b,a+2*b
    G=[[entry(F,a,b,k,l,e,f) for l in range(15)] for k in range(8)]
    if e and f:
        # C(v) is y^2/H(X^2)^2; convert U(x^2,y^2) to U(u,v H(u)^2).
        W=set()
        for i,j in terms:
            mask=scales(16,1)[2*j]
            for r in range(8-i-j):
                if (mask>>(2*r))&1:
                    W.symmetric_difference_update([(i+j+r,i+2*j+r)])
        G=[[sum(G[k-x][l-y] for x,y in W if x<=k and y<=l)%2
             for l in range(15)] for k in range(8)]
    assert G[0][0]
    T=[[0]*15 for _ in range(8)]
    for k,l in itertools.product(range(8),range(15)):
        T[k][l] = int(k==0 and l==0) ^ (sum(G[i][j]*T[k-i][l-j]
                               for i in range(k+1) for j in range(l+1))&1)
    return [(k,l) for k in range(D&1,8,2) for l in range(E&1,15,2)
            if ((D+k)%4 or (E+l)%4) and T[k][l]]


def check():
    F,sizes=bands(7)
    finite=[one(A,h) for h,A in enumerate(F)]
    terms=t7()
    tables={}
    for e,f in itertools.product(range(2),repeat=2):
        table=[[None]*16 for _ in range(16)]
        n=0
        for i,j in itertools.product(range(16),range(16)):
            z=possible(F,i+16,j+16,e,f,terms)
            expect=((not e and not f and i==0 and j%8==0)
                     or (e and not f and i%4==3 and j%2==0))
            assert (not z)==expect
            if z:
                table[i][j]=z[0]
                n+=1
        tables[1+2*e+4*f]=dict(witnesses=table,success=n,total=256)
    return dict(bands=sizes,t7=terms,stability=finite,results=tables)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O.')
    data=check()
    print(data['stability'])
    print({p:v['success'] for p,v in data['results'].items()})
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n','utf8')
