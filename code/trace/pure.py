"""Finite proofs for the two axes on the highest Nicolas--Serre layer.
Inputs to the proof are binary words of arbitrary length. No cutoff.
"""
from pathlib import Path
from itertools import product
from collections import deque
from functools import lru_cache
import json

from hecke import matrices, split, take


def start(p):
    return take(((1,p),),p,1,1)


def step(z,p,i,j,a,b):
    # Read (i,j) as output codes, (a,b) as input codes, low digits first.
    return take(take(z,p,i,a),p,j,b)


def y_on_x():
    # Test y D^xi(i,0), output exponents xi(a,b).
    # q=lowest set bit of i+(i%2), computed via a carry.
    state=(start(5),-1,0,1,False,1,False)
    stack=deque([(state,0,0,0,1)])
    seen=set()
    tests=0
    while stack:
        st,i,a,b,k=stack.popleft()
        if st in seen:continue
        seen.add(st)
        z,carry,status,h,rem,l,tail=st
        # status 0 means i+epsilon zero so far, 1 exactly one 1 digit, 2 more.
        if carry==0:
            got=(0,0) in z
            if status<2:assert not got,(i,a,b,z)
            else:
                # exact signs of a+b+q+1-i and b-q+1
                sh=(1 if h>0 or (h==0 and rem) else 0 if not h else -1)
                sl=(1 if l>0 or (l==0 and tail) else 0 if not l else -1)
                if sh>0 or (not sh and sl>0):assert not got,(i,a,b,sh,sl)
                if sh==sl==0:assert got,(i,a,b,status,st)
            tests+=1
        for x,y,w in product(range(2),repeat=3):
            u=x+(x if carry<0 else carry)
            q=int(status==0 and u&1)
            t=h+y+w+q-x
            r=l+w-q
            new=(step(z,5,y,w,x,0),u//2,min(status+(u&1),2),
                 t//2,rem or bool(t&1),r//2,tail or bool(r&1))
            stack.append((new,i+x*k,a+y*k,b+w*k,k*2))
    return dict(states=len(seen),tests=tests)


def y_top(p):
    # Candidate at total degree i+j for m(0,i+j):
    # i even and i/2 is a bitwise subset of j.
    # The x equation has zero left side. The y equation has the predicted bit.
    # A state (z,c,r) records a Cartier numerator, a carry and a previous j bit.
    init=frozenset([(start(p),1,0)]+([(None,0,0)] if p==5 else []))

    def add(out,v):
        if v in out:out.remove(v)
        else:out.add(v)

    @lru_cache(None)
    def single(s,i,j):
        z,c,r=s
        if z is None:
            return [(None,0,j)] if i<=r else []
        out=set()
        for a,b in product(range(2),repeat=2):
            if a>r:continue
            t=c+i+j-a-b
            if t&1:continue
            z1=step(z,p,i,j,a,b)
            if z1:add(out,(z1,t//2,b))
        return out

    def move(row,i,j):
        t=set()
        for s in row:
            for a in single(s,i,j):add(t,a)
        return frozenset(t)

    stack=deque([init])
    seen=set()
    while stack:
        row=stack.popleft()
        if row in seen:continue
        seen.add(row)
        final=move(move(row,0,0),0,0)
        assert sum(c==0 and (z is None or (0,0) in z) for z,c,r in final)%2==0
        for i,j in product(range(2),repeat=2):
            stack.append(move(row,i,j))
    return len(seen)


def finite():
    rows=matrices(67)[0]
    dual={}
    for k in [7,13,19,21,25,35,41,67]:
        A=[split(i) for i in range(1,k+1,2) if rows[i]>>k&1]
        c=set(A)
        assert max(i+j for i,j in A)<=6
        # xy(x^2+y^2) already suffices through degree 6.
        assert all(((i+3,j+1) in c)==((i+1,j+3) in c)
                   for i in range(3) for j in range(3))
        assert any(i*j for i,j in A)
        dual[k]=A
    return dual

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    obj=dict(axis=y_on_x(),x_identity=y_top(3),y_identity=y_top(5),dual=finite())
    print(obj)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n','utf-8')
