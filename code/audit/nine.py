"""Check N3, N6 and N7 in the polynomial ring over F_2 without a cutoff."""
import json
from pathlib import Path

from identities import P, M, zero, one


def check():
    X,Y,a,b,d,e,p,q,l,t = [P([x]) for x in 'XYabdepqlt']
    u,v = X*X,Y*Y
    w = u+v
    I = M((one,zero,zero,one))
    C = M((one,X+Y,zero,one))
    A = M((zero,one,one,X))
    B = C*A*C
    E = A+B
    T,U,V,F = X*A,X*E,A*E,A*B+B*A
    r = a*I+b*T+d*U+e*V
    z = F*r
    def D(h):
        return Y*h.tr()+X*(C*h).tr() # w D, without any series division
    assert [D(h) for h in [I,A,C,A*C]] == [zero,zero,zero,w]
    h = p*I+q*T+l*U+t*V
    b1 = a*q+b*p+u*b*q+w*d*t+w*e*(q+l)
    e1 = a*t+u*b*(l+t)+u*d*q+e*(p+w*t)
    assert D(h)==w*Y*t and D(C*h)==w*X*(q+t)
    assert D(z*h)==w*Y*(u*b1+w*e1) and D(C*z*h)==w*X*v*b1
    h = p*A+q*E+X*(l*I+t*V)
    Z0,Z1,Z2,Z3 = w*a+u*w*(b+d+e),w*(b+e),w*d+a+u*b+w*e,w*e+u*b
    assert z==Z0*I+Z1*T+Z2*U+Z3*V
    dt = Z2*p+Z1*q+Z3*l+(Z0+u*Z1+w*Z3)*t
    dc = v*(p*(a+u*b+w*e)+q*w*e+l*u*b+u*w*d*t)
    old_dc = v*((p+u*t)*(a+u*b+w*e)+q*w*e+l*u*b)
    assert old_dc+dc==u*v*t*(a+u*b+w*(d+e))
    assert D(h)==w*X*Y*t and D(C*h)==w*(p+u*t)
    assert D(z*h)==w*X*Y*dt and D(C*z*h)==w*dc
    return dict(ring='F2[X,Y,a,b,d,e,p,q,l,t]',N3=True,N6=True,N7=True,cutoff=None)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    data = {"symbolic": check()}
    print(data)
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(data, indent=2) + "\n", encoding="utf-8"
    )
