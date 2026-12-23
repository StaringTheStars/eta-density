"""All-word check of the leading Nicolas--Serre coefficients."""
from pathlib import Path
import sys
import json
here=Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'trace'))
from eta_axes import Action, buildspan, dot, hecke, move
from hecke import interleave, matrices, take


def forward(p=1,reverse=False):
    # Verify a+dx=i+2*r and j=b+dy+2*r.
    # Current low bits determine the preceding r bit. Input is (i,j,a,b).
    states=[(int(p==3),-int(p==5),-1,0)]
    W=[[] for _ in range(16)]
    final=0
    for k,(s,t,parity,gate) in enumerate(states):
        if s==t==0:
            final |= 1<<k
        for z in range(16):
            i,j,a,b=[(z>>q)&1 for q in range(4)]
            u,v=s+a-i,t+j-b
            r=u&1
            if r!=(v&1) or (r and (i or not gate)):
                W[z].append(0)
                continue
            e=i if parity==-1 else parity
            nxt=(u//2,v//2,e,e^(b if reverse else j))
            if nxt not in states:states.append(nxt)
            W[z].append(1<<states.index(nxt))
    return Action(1,W,final,len(states))



def identity(p=1):
    # Map a pair to itself, or decrease the first/second coordinate by one.
    states=[(int(p==3),int(p==5))]
    W=[[] for _ in range(16)]
    final=0
    for k,(s,t) in enumerate(states):
        if s==t==0:
            final |= 1<<k
        for z in range(16):
            i,j,a,b=[(z>>q)&1 for q in range(4)]
            u,v=s+a-i,t+b-j
            if (u|v)&1:
                W[z].append(0)
            else:
                nxt=(u//2,v//2)
                if nxt not in states:states.append(nxt)
                W[z].append(1<<states.index(nxt))
    return Action(1,W,final,len(states))


def summation(T,p):
    # X: T(i-k,j; a-1-k,b).  Y: T(i-a,j-k; 0,b-1-k).
    def one(z,V):
        i,j,a,b=[(z>>q)&1 for q in range(4)]
        out=0
        mask=(1<<T.r)-1
        for g in range(4 if p==3 else 8):
            row=(V>>(g*T.r))&mask
            if not row:continue
            x,y,z0=g&1,(g>>1)&1,g>>2
            for k in (0,1):
                if p==3:
                    m,n=i-k-x,a-k-y
                    digit=(m&1)+2*j+4*(n&1)+8*b
                    g2=-(m//2)-2*(n//2)
                else:
                    m,n,h=i-a-x,j-k-y,b-k-z0
                    digit=(m&1)+2*(n&1)+8*(h&1)
                    g2=-(m//2)-2*(n//2)-4*(h//2)
                out ^= move(T.W[digit],row) << (g2*T.r)
        return out
    start=T.a<<((2 if p==3 else 4)*T.r)
    B=buildspan(start,one,lambda v:dot(v,T.b))
    return B.rev().reduce().rev()


def leading_test():
    B=forward()
    C=forward(reverse=True)
    assert not (B.pair(C)^identity()).r
    assert not (C.pair(B)^identity()).r
    data=[]
    for p in (3,5):
        M=hecke(p,0)
        A=forward(p)
        D=M.pair(B)
        Z=A^D
        assert not Z.r
        assert not (C.pair(D)^identity(p)).r
        data.append(dict(prime=p,states=B.r,reverse=C.r,shift=A.r,hecke=M.r,
                         product=D.r,residual=Z.r))
    return data


def bands(depth,show=False):
    G=[identity()]
    F=[forward()]
    C=forward(reverse=True)
    shifts=[identity(3),identity(5)]
    checked=[]
    for h in range(1,depth+1):
        M=[]
        for p in (3,5):
            D=hecke(p,h).pair(F[0])
            for t in range(1,h):
                D=D^hecke(p,h-t).pair(F[t])
            U=C.pair(D)
            M.append(U)
        if show:print(h,[s.r for s in M],flush=True)
        G.append(summation(M[0],3)^summation(M[1],5))
        F.append(F[0].pair(G[h]))
        if show:print('results',h,G[h].r,F[h].r,flush=True)
        for i,S in enumerate(shifts):
            assert not (G[h].pair(S)^S.pair(G[h])^M[i]).r
        checked.append(dict(loss=2*h,rhs=[s.r for s in M],normalized=G[h].r,
                            forward=F[h].r))
    return F,checked


def weight(p):
    # Prove i+2*j >= a+2*b+loss on every nonzero matrix entry.
    from itertools import product
    loss=1 if p==3 else 2
    seen=set()
    todo=[(take(((1,p),),p,1,1),-loss)]
    while todo:
        z,c=todo.pop()
        if (z,c) in seen:continue
        seen.add((z,c))
        assert (0,0) not in z or c>=0
        for i,j,a,b in product(range(2),repeat=4):
            q=take(take(z,p,a,i),p,b,j)
            if q:
                todo.append((q,(c+i+2*j-a-2*b)//2))
    return dict(prime=p,states=len(seen),drop=loss)


def reverse_bands(F,depth):
    C=[forward(reverse=True)]
    for h in range(1,depth+1):
        T=F[h].pair(C[0])
        for k in range(1,h):
            T=T^F[k].pair(C[h-k])
        C.append(C[0].pair(T))
    return C


def small(F,C):
    from itertools import product
    code=interleave
    rows,inv,_,_=matrices(511)
    n=0
    for i,j,a,b in product(range(16),repeat=4):
        h=(i+j-a-b)//2
        if h<0 or i+j!=a+b+2*h or h>=len(F):continue
        x,y=code(i,j),code(a,b)
        assert (rows[y]>>x)&1==F[h](i,j,a,b)
        if h<len(C):
            assert (inv[y]>>x)&1==C[h](i,j,a,b)
        n+=1
    return n


def check(depth=4):
    data=leading_test()
    F,rows=bands(depth,show=True)
    C=reverse_bands(F,min(depth,3))
    return dict(leading=data,bands=rows,inverse=[a.r for a in C],
                weight=[weight(3),weight(5)],finite=small(F,C))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O.')
    data=check()
    print(data)
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n','utf8')
