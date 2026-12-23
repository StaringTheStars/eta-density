"""Finite-state checks and exceptional sets at level nine."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import json

from level_ops import equation, op, rational, reduction, sequence, step
from eta_axes import basis, digits, move, symbols
from nine import bits, split, values, xor


def one_axis(r):
    # T_13 C^k with second index 0, first index i>=16.
    # If r=1 and i even or r=5 and i odd, use q=2^v(i+(i%2)).
    # Otherwise use q=2 for i=1,2 mod 4, q=4 for i=3,4 mod 8,
    # and (i-6,1) for i=7,0 mod 8.
    z0,den=rational(13,r)
    st=(z0,0,1,0,0,0,0,0,False,0,False)
    states=[st]
    seen=set(states)
    for z,low,h,carry,count,mode,k,x,r0,y,r1 in states:
        if h==16 and k and not carry:
            got=(0,0) in z
            if mode==1 and count<2:assert not got
            else:
                sh=1 if x>0 or x==0 and r0 else -1 if x<0 else 0
                sl=1 if y>0 or y==0 and r1 else -1 if y<0 else 0
                if sh>0 or sh==0 and sl>0:assert not got,(r,low,count,mode,sh,sl)
                if sh==sl==0:assert got,(r,low,count,mode,sh,sl)
        for i,a,b in product(range(2),repeat=3):
            m=(1 if i==(r==5) else 2) if h==1 else mode
            w=i+(i if h==1 else carry)
            # q as a single bit. If the opposite parity and q>=8, use q=2 and extra loss 2.
            q=int(count==0 and w&1 and (m==1 or h<8))
            # With q0>=8, required differences are (a+b+5-i,b-1);
            # common formula a+b+1+q-i,b+1-q ; add 4,-2 at positions 2 and 1.
            k0=x+a+b-i+q+int(h==1)
            # The correction when h=4 and first two output digits already read.
            if m==2 and h==4 and count==0 and not (w&1):
                k0+=1
                # Would have to subtract 1/2 at this position. Use a scaled b instead.
            sy=y+2*b-2*q+2*int(h==1)
            if m==2 and h==4 and count==0 and not (w&1):sy-=1
            nx=step(z,den,i+4*a+8*b)
            nh=min(16,2*h)
            t=(nx,(low+i*h)%16,nh,w//2,min(2,count+(w&1)),m,k or (h==16 and i),
               k0//2,r0 or bool(k0&1),sy//2,r1 or bool(sy&1))
            if t not in seen:
                seen.add(t)
                states.append(t)
    return len(states)


def layer_one(r):
    # Column j=1. Verify y^2 top coefficients for all i>=16 using output degree and b.
    def candidate(i):
        if i%4 in (1,2):return 4,1
        if i%8 in (3,4):return 6,3
        if r==1:return (8,1) if i%8==7 else (6,1)
        if i%8==7:return 6,1
        return (12,1) if i==0 else (10,7)
    n=4 if r==1 else 6
    Y=op(13,r,n)
    V=Y.pair(Y)
    got=[]
    for s,A in enumerate(V.z):
        d=2+2*s
        @lru_cache(None)
        def move1(c,v):
            h,l,high,b=c
            y=(h==1)
            return [( (min(16,h*2),(l+h*i)%16,high or (h==16 and i),min(8,b+h*u)),
                      move(A.W[i+2*y+4*a+8*u],v))
                     for i,a,u in product(range(2),repeat=3)]
        cur=((1,0,0,0),A.a)
        states=[cur]
        seen=set(states)
        for c,v in states:
            h,l,high,b=c
            g,q=candidate(l)
            if high and d<=g:
                t=(v&A.b).bit_count()%2
                if d<g or b>q:assert t==0,(r,c,d,g,q)
            for pair in move1(c,v):
                if pair not in seen:
                    seen.add(pair)
                    states.append(pair)
        # Also check nonvanishing at a=i+1-g-q, b=q using an existential
        # input test on the output support constrained by b.
        @lru_cache(None)
        def move2(R,i,first):
            return basis(move(A.W[i+2*first+4*a],v) for v in R for a in range(2))
        extras=[]
        for l in range(16):
            g,q=candidate(l)
            if g!=d:continue
            R=(A.a,)
            for j in range(4):
                f=(l>>j&1)+2*(j==0)+8*(q>>j&1)
                R=basis(move(A.W[f+4*a],v) for v in R for a in range(2))
            E=[(R,False)]
            seen2=set(E)
            for R,high in E:
                if high:assert any((v&A.b).bit_count()%2 for v in R),(r,d,l,q)
                for i in range(2):
                    pair=move2(R,i,False),high or bool(i)
                    if pair not in seen2:
                        seen2.add(pair)
                        E.append(pair)
            extras.append([l,len(E)])
        got.append(dict(drop=d,states=len(states),rank=A.r,extra=extras))
    return got

def descent(p,r):
    num,den=rational(p,r)
    d=1 if p in (7,13) else 0
    e=1 if p==13 else 0
    states=[(num,d,e,False)]
    seen=set(states)
    for z,c,h,rem in states:
        if c==0:
            yes=(0,0) in z
            if h==0 and not rem:assert yes,(p,r,c,h,rem)
            elif h>=0 or p==5:assert not yes,(p,r,c,h,rem)
        for s in symbols:
            i,j,a,b=((s>>t)&1 for t in range(4))
            d=c+a+b-i-j
            if d%2:continue
            t=h+b-j
            w=(step(z,den,s),d//2,t//2,rem or bool(t&1))
            if w not in seen:
                seen.add(w)
                states.append(w)
    return len(states)

def major(r):
    X=op(7,5,2)
    Y=op(13,5,2)
    Z=op(5,1,2)
    if r==5:
        Z=op(5,5,2).pair(Z)
    M=Z.pair(X.pair(X)).pair(Y.pair(Y))
    return M.z[0]^M.z[1]


def exc(r):
    N=180
    X,Y,Z,T=[sequence(p,s,N) for p,s in [(7,5),(13,5),(5,1),(5,5)]]
    vals=[]
    for i in range(N):
        z=Z[i] if r==1 else values(Z,T[i])
        for p in [X,Y]*2:z=values(p,z)
        if not z:vals.append((6*i+r,*split(2*i+1)))
    return vals


def bigj(r):
    t=major(r)
    bad={(i,j) for k,i,j in exc(r) if j>=2 and max(i,j)<16}
    @lru_cache(None)
    def step2(rows,x):
        return basis(move(t.W[x+4*y],v) for v in rows for y in digits)

    states=[((t.a,),0,0,0,0,1)]
    seen=set(states)
    for row,i,j,s,m,h in states:
        if j>=2:
            yes=any((v&t.b).bit_count()%2 for v in row)
            # s=popcount j (saturated), m tracks j+1 power of 2
            dihedral= (r==5 and i==0 and m in (1,2)) or (r==1 and ((i==0 and s==1) or (i==1 and m in (1,2))))
            want=(i,j) not in bad and not dihedral
            assert yes==want,(r,i,j,s,m,h,yes,want)
        for x in digits:
            nr=step2(row,x)
            ni=min(16,i+h*(x&1))
            nj=min(16,j+h*(x>>1))
            ns=min(2,s+(x>>1))
            # m=0 empty word of ones, m=1 nonempty ones only; m=2 just zeros after ones; m=3 violation.
            if x>>1:
                nm=1 if m<=1 else 3
            else:
                nm=2 if m!=3 else 3
            a=(nr,ni,nj,ns,nm,min(16,h<<1))
            if a not in seen:
                seen.add(a)
                states.append(a)
    return dict(rank=t.r,states=len(states),rows=len({v[0] for v in states}),
                maxdim=max(len(v[0]) for v in states))

def family(k):
    return k==1 or any(k in (1+4**i,1+3*(1<<i),3+(1<<i))
                       for i in range(1,k.bit_length()+1))


def exceptions():
    return sorted(k for r in (1,5) for k,i,j in exc(r) if not family(k))


def small():
    # Full 16-by-16 code square. Include ALL i,j<16, not only k<=1080.
    n=256
    Z=sequence(5,1,n)
    V=sequence(5,5,n)
    X=sequence(7,5,n)
    Y=sequence(13,5,n)
    extra=[]
    for i in range(n):
        for r in (1,5):
            k=6*i+r
            f=Z[i] if r==1 else values(Z,V[i])
            for p in (Y,X)*2:f=values(p,f)
            if not f and not family(k):extra.append(k)
            if family(k):assert not f
    assert extra==exceptions()
    return extra


def matrix_test():
    from nine import Level
    L=Level(259,direct=True)
    tests=0
    for p in (5,7,13):
        for r in (1,5):
            R=sequence(p,r,44)
            for k in range(r,260,6):
                h=L.shift(L.forms[k],L.factors[p])
                if r==1 and p==5:h=L.shift(h,L.Q2)
                z=xor(L.forms[(p*r%6)+6*j] for j in bits(R[k//6]))
                assert z==h,(p,r,k)
                tests+=1
    return tests

def special():
    n=256
    Z=sequence(5,1,n)
    X=sequence(7,5,n)
    Y=sequence(13,5,n)
    out=[]
    for k in small():
        t=Z[k//6] if k%6==1 else 1<<(k//6)
        if not values(X,values(Y,t)):out.append(k)
    assert out==[29,31,37,53,55,61,73,101,103,121,127]
    return out


def main():
    out={'equations':{p:equation(p) for p in (5,7,13)}}
    out['drops']={str((p,r)):reduction(p,r) for p in (5,7,13) for r in (1,5)}
    out['leading']={p:descent(p,5) for p in (5,7,13)}
    out['cases']={r:{'j0':one_axis(r),'j1':layer_one(r),'j2up':bigj(r)} for r in (1,5)}
    out['matrix_test']=matrix_test()
    out['exceptional']=small()
    assert len(out['exceptional'])==49
    out['special']=special()
    print(out['drops'],out['leading'],out['special'])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n','utf8')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main()
