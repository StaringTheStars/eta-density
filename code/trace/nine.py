"""CMM densities on the nine-level subspace, using Hecke matrices over F2."""
from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt
import sys
import json
import argparse
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from exact import one,average,Basis,split
from coordinate import bits,mul

J=(1,5,7,11,13,17,19,23)
GRADE={1:1,7:3,13:5,19:7}


def xor(items):
    y=0
    for x in items:y^=x
    return y


def dilate(a):
    return sum(1<<(2*j) for j in bits(a))


def code(i,j):
    return 5+6*dilate(i)+12*dilate(j)


def reverse(w,r):
    t=[0]*r
    for j,z in enumerate(w):
        for i in bits(z):t[i]|=1<<j
    return t


def values(Z,p):
    return xor(Z[i] for i in bits(p))


class Linear:
    def __init__(self,L):
        self.piv={}
        for i,w in enumerate(L):
            lab=1<<i
            while w:
                l=w.bit_length()-1
                if l not in self.piv:
                    self.piv[l]=(w,lab)
                    break
                u,t=self.piv[l]
                w^=u
                lab^=t
            else:raise ValueError('rank failure')

    def __call__(self,w):
        lab=0
        while w:
            u,t=self.piv[w.bit_length()-1]
            w^=u
            lab^=t
        return lab


def theta_powers(terms,limit):
    # C=q*c(q^24), c over F2. Store c(t)^k through the requested cutoff.
    upper=limit//24
    mask=(2<<upper)-1
    support=[(a*a-1)//24 for a in range(1,1+isqrt(24*upper+1)) if gcd(a,6)==1]
    powers={}
    basic=1
    prev=0
    for k in sorted(terms):
        for _ in range(k-prev):
            basic=xor(basic<<s for s in support)&mask
        powers[k]=basic
        prev=k
    return powers


def monlist(h):
    return [(a,t-a) for t in range(h+1) for a in range(t+1)]


class Level:
    def __init__(self,n,direct=False):
        if n<1:raise ValueError('positive bound required')
        self.n=n
        # Preimages of C^(6r+1) under T5 require C^(6j+5) through j=r.
        self.maxh=max(sum(split(2*m+1)) for m in range((n-1)//6+1))
        self.H=h=2*(self.maxh+2)
        self.mon=monlist(h)
        self.pos={q:i for i,q in enumerate(self.mon)}
        self.indices=K=sorted(code(i,j) for i,j in self.mon)
        self.where={k:i for i,k in enumerate(K)}
        self.N=L=len(K)
        self.cpowers=P=theta_powers(set(K)|set(range(1,n+1,6)),13*K[-1]) if direct else theta_powers([q for q in K if q<=125],125)
        if not direct:from level_ops import sequence

        def coef(k,q):
            d=q-k
            return 0 if d<0 or d%24 else (P[k]>>(d//24))&1
        def hecke(k,p,q):
            return coef(k,p*q) ^ (coef(k,q//p) if q%p==0 else 0)
        def vector(k,func,row):
            return sum(1<<i for i,r in enumerate(row) if func(k,r))

        if direct:inv=Linear([vector(k,coef,K) for k in K])
        def dual(p):
            if direct:
                Lx=[inv(vector(k,lambda a,q:hecke(a,p,q),K)) for k in K]
            else:
                table=sequence(p,5,K[-1]//6+1)
                Lx=[sum(1<<self.where[5+6*i] for i in bits(table[k//6])) for k in K]
            return reverse(Lx,L)
        x,y=self.x,self.y=dual(7),dual(13)
        # Row of coefficients against C^k, k in K.
        rows=[]
        for i,j in self.mon:
            if i:row=values(x,rows[self.pos[i-1,j]])
            elif j:row=values(y,rows[self.pos[i,j-1]])
            else:row=1
            rows.append(row)
        self.dualrows=rows
        self.columns=reverse(rows,L)
        idx=list(range(1,n+1,6))
        five=Linear([vector(k+4,lambda a,q:hecke(a,5,q),idx) for k in idx] if direct else sequence(5,5,len(idx)))
        self.forms={k:self.columns[self.where[k]] for k in range(5,n+1,6)}
        self.pre={}
        for k in idx:
            v=five(vector(k,coef,idx) if direct else 1<<(k//6))
            assert v.bit_length()==(k-1)//6+1
            self.pre[k]=v
            self.forms[k]=xor(self.columns[self.where[5+6*j]] for j in bits(v))
        for k,v in self.forms.items():
            assert not v>>(len(monlist(self.maxh)))
        # Algebra coordinates T_5^2 and the eight Hecke multipliers.
        dualinv=Linear(rows)
        def operator(q):
            return dualinv(sum(1<<i for i,k in enumerate(K) if coef(k,q)))
        self.Q2=operator(125)
        self.factors={j:operator(5*j if j%6==1 else j) for j in J}
        assert self.factors[1]==self.factors[5]==1
        assert self.factors[7]==1<<self.pos[1,0]
        assert self.factors[13]==1<<self.pos[0,1]
        assert all(not ((a|b)&1) for a,b in self.support(self.Q2))
        self.Q=set((a//2,b//2) for a,b in self.support(self.Q2))
        assert {(1,0),(0,1)}<=self.Q and all((a+b)%2 for a,b in self.Q)
        self.scales()

    def support(self,z):
        return [self.mon[i] for i in bits(z)]

    def scales(self):
        h=self.maxh+1
        mask=(2<<h)-1
        def power(a,e):
            r=1
            while e:
                if e&1:r=mul(r,a,mask)
                e>>=1
                a=mul(a,a,mask)
            return r
        def subst(a):
            return xor(power(a,j)<<i for i,j in self.Q)&mask
        r=0
        for i in range(1,h+1):
            r^=subst(r)&(1<<i)
        assert not subst(r) and r&2
        self.diag=r
        self.scale=invpow(r>>1,self.maxh)
        self.z0=sum(1<<i for i,j in self.Q if not j)
        self.z1=sum(1<<j for i,j in self.Q if not i)

    def shift(self,v,z):
        # Pair F with x^i y^j times the algebra element z.
        out=0
        for a,b in self.support(v):
            for i,j in self.support(z):
                if a>=i and b>=j:
                    out^=1<<self.pos[a-i,b-j]
        return out

    def term(self,k,j):
        v=self.forms[k]
        if k%6==1 and j%6==5:v=self.shift(v,self.Q2)
        v=self.shift(v,self.factors[j])
        return self.evaluate(v,(k*j)%24)

    def eta(self,k):
        terms=[self.term(k,j) for j in J]
        return terms,[sum(terms),sum(terms[:4]),sum(terms[:2]),terms[0],terms[0]]

    def evaluate(self,v,i):
        if not v:return Fraction(0)
        if i in GRADE:
            f={}
            for a,b in self.support(v):
                for d in bits(self.scale[b]):
                    if d<=a:f[a-d,b]=f.get((a-d,b),0)^1
            return one(f,GRADE[i])/2
        sub=self.support(v)
        if i==23:return Fraction(1,16)
        if i==5:
            if any(a*b for a,b in sub):return Fraction(1,16)
            fu=sum(1<<a for a,b in sub if b==0)
            fv=sum(1<<b for a,b in sub if a==0 and b)
            q0=unscale(fu,self.z0>>1)
            q1=unscale(fv,self.z1>>1)
            return (1-average(q0<<1,True)*average(q1<<1,True))/16
        if i in (11,17):
            if i==11:
                if any(b for a,b in sub):return Fraction(1,16)
                f=sum(1<<a for a,b in sub)
                z=self.z0
            else:
                if any(a for a,b in sub):return Fraction(1,16)
                f=sum(1<<b for a,b in sub)
                z=self.z1
            g=unscale(f,z>>1)
            assert all(d%2==1 for d in bits(g))
            m=sum(1<<((d+1)//2) for d in bits(g))
            return (1-average(m,False))/16
        raise AssertionError(i)


def invpow(a,h):
    assert a&1
    mask=(2<<h)-1
    z=(a^1)&mask
    iv=1
    while z:
        iv^=mul(iv,z,mask)
        z=mul(z,z,mask)
    assert mul(a,iv,mask)==1
    p=[1]
    for _ in range(h):p.append(mul(p[-1],iv,mask))
    return p


def unscale(f,z,A=1):
    if f<=1:return f
    h=f.bit_length()-1
    q=mul(A,invpow(z,h)[1],(2<<h)-1)
    return xor(f>>j for j in bits(q))


class Densities:
    """Exact eta densities for a batch. The setup cost is included."""
    def __init__(self,data):
        self.data=sorted(set(data))
        if not all(isinstance(x,int) and x>0 for x in self.data):
            raise ValueError('eta exponents must be positive integers')
        specs={}
        for x in self.data:
            t=(x&-x).bit_length()-1
            r=x>>t
            specs[x]=(t,r//3 if r%3==0 else r,1 if r%3==0 else 9)
        self.specs=specs
        L=[r for t,r,j in specs.values() if j==1 and t<4]
        W=[r for t,r,j in specs.values() if j==9 and t<5]
        if L:self.base=Basis(max(L))
        if W:self.level=Level(max(W))
        self.cache={}

    def __call__(self,x):
        t,r,j=self.specs[x]
        if t>=(4 if j==1 else 5):return Fraction(0)
        if (j,r) not in self.cache:
            self.cache[j,r]=(self.base if j==1 else self.level).eta(r)[1]
        return self.cache[j,r][t]


def tests():
    from level_proof import small,special
    K=small()
    L=Level(max(K))
    A=Level(259)
    D=Level(259,direct=True)
    assert all(getattr(A,k)==getattr(D,k) for k in vars(A) if k!='cpowers')
    for k in A.forms:
        assert A.eta(k)==L.eta(k)
    cases={}
    for k in K:
        a,t=L.eta(k)
        assert max(t)<=Fraction(5,8)
        assert (t[0]==Fraction(5,8))==(k==23)
        cases[k]=list(map(str,a+t))
    r=list(range(1,133))+[147,219,1176]
    E=Densities(r)
    v={k:str(E(k)) for k in r}
    assert [k for k in r if E(k)==Fraction(5,8)]==[21,23,39,57,63,105]
    assert v[1176]=='17/128' and v[80]=='1/8'
    assert all(E(x)==Fraction(1,4) for x in (36,60,72,120))
    return dict(compared_bound=259,special=special(),exceptions=cases,table=v)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int,nargs='*',help='positive eta exponents')
    args=parser.parse_args()
    if args.n:
        F=Densities(args.n)
        for n in args.n:print('D(%d)'%n,F(n))
    else:
        d=tests()
        print('special',d['special'])
        print('exceptions',len(d['exceptions']))
        print('maximum at',[k for k,a in d['table'].items() if a=='5/8'])
        Path(__file__).with_suffix('.json').write_text(json.dumps(d,indent=2)+'\n','utf8')
