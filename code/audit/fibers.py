"""Compare a direct even-word orbit with the chart through degree 4 in u,v.
Independent of the trace implementation. Includes symbolic tests over F2 with
no degree cut, using the audit implementation from identities.py.
"""
from collections import Counter
from itertools import product
from pathlib import Path
from fractions import Fraction
import json
from identities import P as formal, M, zero, one


def symbolic():
    X,Y,a,b,d,z,p,q,l,s = [formal([x]) for x in 'XYabdzpqls']
    u,v=X*X,Y*Y
    w=u+v
    I = M((one,zero,zero,one))
    C = M((one,X+Y,zero,one))
    A = M((zero,one,one,X))
    B = C*A*C
    T,U,V,F = X*A,X*(A+B),A*(A+B), A*B+B*A
    r=(u*a)*I+b*T+d*U+(u*z)*V
    H=p*I+q*T+l*U+s*V
    assert r.det()==u*(b*b+u*(a*a+a*b)+w*(d*d+d*b)+u*w*(z*z+z*(a+d)))
    assert (F*r*H).tr()==u*v*w*((p+w*s)*z+s*a+(l+s)*b+q*d)
    G=A*A
    J=B*B
    Z=A*B
    assert G*J==I+U+u*Z
    assert (G*J).tr()==u*v
    assert (G*Z).tr()==(J*Z).tr()==(one+u)*v+u
    assert (G*J*Z).tr()==v+u*v*v
    return True


def mon(i,j):
    return 1<<(i+6*j)


def cut(n):
    return sum(mon(i,d-i) for d in range(n) for i in range(d+1))


cap=cut(5)
def u(x):
    return (x<<1)&cap


def v(x):
    return (x<<6)&cap


def w(x):
    return u(x)^v(x)


def direct():
    # Four traces tr(H), tr(HT), tr(HU), tr(HV) with H an even word.
    # Apply products by A^2, B^2, AB, using the multiplication table G7.
    def successors(state):
        a,b,c,d=state
        h=a^b
        i=b^u(a^b)
        j=c^u(d)
        k=d^c^u(d)
        yield h,i,j,k
        yield h^c, i^u(d^c^w(a)), j^u(w(a)), k^w(b^c^u(a))
        yield h^d, i^c^w(b), j^w(b), k^w(a^d)

    initial=(0,u(1),0,w(1))
    stack=[initial]
    seen={initial}
    hist=Counter()
    while stack:
        state=stack.pop()
        hist[state[0]]+=1
        for elt in successors(state):
            if elt not in seen:
                stack.append(elt)
                seen.add(elt)
    return hist


def chart():
    # Bare matrix calculations in X,Y to get representatives H, independent
    # of the even-word trace transitions above. Need only constant and linear
    # u,v terms of H's four coordinates in G19 after factoring uvw.
    # We instead compute H via the formal matrix API and obtain u,v traces.
    X,Y = formal(['X']),formal(['Y'])
    I=M((one,zero,zero,one))
    C=M((one,X+Y,zero,one))
    A=M((zero,one,one,X))
    B=C*A*C
    T,U,V,F=X*A,X*(A+B),A*(A+B),A*B+B*A
    reps=[]
    for gen in A*A,B*B,A*B:
        acc=[I]
        for _ in range(7):
            acc.append(acc[-1]*gen)
        reps.append(acc)
    def extract(polynomial):
        bits=0
        for term in polynomial:
            i,j=term.count('X'),term.count('Y')
            if i+j<=8:
                assert i%2==j%2==0
                bits ^= mon(i//2,j//2)
        return bits
    # Only 512 parameter choices are necessary. Later bits cannot change a
    # term through degree 4 by G19. Count independently by actual matrices.
    vals=[formal([x for i,x in enumerate(('', 'XX','YY')) if (j>>i)&1])
          for j in range(8)]
    uv=X*X
    ww=X*X+Y*Y
    shifts=Counter()
    for a,b,d in product(vals,repeat=3):
        z=b*b+uv*(a*a+a*b)+ww*(d*d+d*b)
        r=(uv*a)*I+b*T+d*U+(uv*z)*V
        perturbation=F*r
        # Basis for H is I,T,U,V. Compress identical increments.
        shifts[tuple(extract((perturbation*h).tr()) for h in (I,T,U,V))]+=1
    # For the chart compare all conditional trace distributions to the
    # predicted values, extracting the constants of H's coefficients by
    # matrix multiplication in the even subalgebra, and check G20, G28.
    hist=Counter()
    def step(H,i):
        p,q,l,s=H
        a=p^u(q^w(l))
        b=q^p^u(q)^w(s)
        c=l^u(l)^s
        d=s^u(l)
        if i==1:
            return a^u(w(l)),b^w(s),c^p,d^u(q)
        if i==2:
            return a^u(w(l))^w(s),b^w(l),c^q^w(l),d^p^u(q)^w(s)
        return a,b,c,d
    for i,j,k in product(range(8),repeat=3):
        P,Q,L,S=1,0,0,0
        for gen,times in enumerate((i,j,k)):
            for _ in range(times):
                P,Q,L,S=step((P,Q,L,S),gen)
        base=u(Q)^w(S)
        assert base==extract((reps[0][i]*reps[1][j]*reps[2][k]).tr())
        assert (Q&1,(L^(Q&S))&1,S&1)==((i+j+k)&1,(j+k)&1,k&1)
        if i&j&1 and not k&1:
            x=((i-j)//2)&1
            y=(k//2)&1
            assert base&cut(4)==mon(1,1)^(x*mon(2,0))^(y*mon(0,2))^((x*y)*w(mon(1,1)))
        key=[data&cut(2) for data in (P,Q,L,S)]
        for shift,count in shifts.items():
            ans=base
            for a,b in zip(key,shift):
                if a&1:ans ^= b
                if a&2:ans ^= u(b)
                if a&64:ans ^= v(b)
            hist[ans]+=count
    return hist


def all_forms(hist):
    total=sum(hist.values())
    labels=[mon(i,d-i) for d in range(1,5) for i in range(d+1)]
    data=[0]*(1<<len(labels))
    for x,freq in hist.items():
        data[sum(1<<i for i,a in enumerate(labels) if a&x)]=freq
    for i in range(len(labels)):
        h=1<<i
        for j in range(len(data)):
            if not j&h:
                x,y=data[j],data[j+h]
                data[j],data[j+h]=x+y,x-y
    counts={1:Counter(),2:Counter()}
    for j,sign in enumerate(data):
        dual=sum(x for i,x in enumerate(labels) if j>>i&1)
        level=0
        for a in (1,2,64):
            if (dual&w(v(u(a)))).bit_count()&1:
                level=1 if a==1 else 2
        if level:
            delta=Fraction(total-sign,8*total)
            assert Fraction(15,128)<=delta<=Fraction(17,128)
            counts[level][str(delta)]+=1
    return counts


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    assert symbolic()
    hist=direct()
    other=chart()
    a,b=sum(hist.values()),sum(other.values())
    assert set(hist)==set(other)
    assert all(hist[x]*b==other[x]*a for x in hist)
    out=dict(symbolic=True,orbits=a,chart=b,traces=len(hist),distributions=all_forms(hist))
    print(out)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n','utf8')
