"""Exact symbolic checks of the trace identities. No degree cuts or evaluations."""
from pathlib import Path
import json


class P(frozenset):
    # A monomial is a sorted string of variable letters over F_2.
    def __add__(self,r):
        return P(self ^ r)

    def __mul__(self,r):
        if not isinstance(r, P):
            return NotImplemented
        out = set()
        for x in self:
            for y in r:
                out ^= {''.join(sorted(x+y))}
        return P(out)


zero,one = P(),P([''])


class M(tuple):
    def __add__(self,r):
        return M(x+y for x,y in zip(self,r))

    def __rmul__(self,r):
        return M(r*x for x in self)

    def __mul__(self,r):
        a,b,c,d = self
        e,f,g,h = r
        return M((a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h))

    def tr(self):
        return self[0]+self[3]

    def det(self):
        return self[0]*self[3]+self[1]*self[2]

    def adj(self):
        return M((self[3],self[1],self[2],self[0]))


def check():
    X,Y,a,b,d,e,p,q,l,s = [P([x]) for x in 'XYabdepqls']
    u,v = X*X,Y*Y
    w = u+v
    I = M((one,zero,zero,one))
    C = M((one,X+Y,zero,one))
    A = M((zero,one,one,X))
    B = C*A*C
    assert C*C == I and A.det()==C.det()==one
    assert C*A==A*C+X*C+Y*I and B==A+X*I+Y*C
    E = A+B
    T,U,V,F = X*A,X*E,A*E,A*B+B*A
    assert F==w*I+U and F*F==(v*w)*I and F.det()==v*w
    assert A*F*A == B*F*B == F
    rows = [
        [u*(I+T),u*V,U+u*V],
        [u*(V+U+w*I),(u*w)*I,w*(T+u*I+U)],
        [U+w*T,w*T,w*(I+V)]]
    for row,z in zip(rows,(T,U,V)):
        assert [z*g for g in (T,U,V)]==row
    r = a*I+b*T+d*U+e*V
    assert r.tr()==u*b+w*e
    assert (F*r).tr()==v*w*e and (F*r*A).tr()==X*v*w*d
    assert (F*r*E).tr()==X*v*w*b and (C*F*r).tr()==X*Y*w*(b+e)
    K=I+F*r
    assert K.det()==one+v*w*(e+r.det())
    assert K.adj()==I+F*(r+e*F)
    assert A*B*(B*A).adj()==I+F*((one+u)*I+T+U+V)
    sA,sB = a+w*d,a+w*(b+d+e)
    LA,LB = A.adj()*r*A.adj(),B.adj()*r*B.adj()
    assert LA+r==r.tr()*I+sA*(T+u*I)
    assert LB+r==r.tr()*I+sB*(T+U+u*I)
    assert LA+LB==w*(b+e)*(T+u*I)+sB*U
    assert A*K*A.adj()==I+F*LA and B*K*B.adj()==I+F*LB
    h = p*A+q*E+X*(l*I+s*V)
    assert (F*r*h).tr()==X*v*w*(p*d+q*b+l*e+s*(a+u*b+w*e))
    h = p*I+q*T+l*U+s*V
    left = a*q+b*p+u*b*q+w*d*s+w*e*(q+l)
    right = a*s+u*b*(l+s)+u*d*q+e*(p+w*s)
    assert (C*F*r*h).tr()==X*Y*w*(left+right)
    out=dict(ring='F2[X,Y,a,b,d,e,p,q,l,s]',cutoff=None,
             b_product=sorted(left), e_product=sorted(right),
             G2=True,G7=True,G8=True,G9=True,G11=True,
             conjugates=True,trace_increments=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n','utf8')
    print(out)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
