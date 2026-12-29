"""Check the mixed-operator theorem on the 20 archived rational students.
Works in exact integer arithmetic. Certificates on the eight polynomial basis
vectors extend to every learned linear combination. The actual coefficients are
also checked for rank and a nonzero leading tail.
"""
from pathlib import Path
import sympy as s
import numpy as np, csv
ROOT=Path(__file__).resolve().parent
x=s.Symbol('x')
def exact_coeff(row):
    z=[float(a).as_integer_ratio() for a in row]
    scale=max(b for a,b in z)
    return [a*(scale//b) for a,b in z]
def action(P,d):
    # qD(P/q^d)=(qP'-d q'P)/q^d, q=x^2+4.
    return (x*x+4)*s.diff(P,x)-2*d*x*P
def angular_matrix(d):
    return s.Matrix.hstack(*[s.Matrix([s.expand(action(x**j,d)).coeff(x,k) for k in range(2*d+1)]) for j in range(2*d+1)])
def real_coefficient(poly):
    return [str(x) for x in poly.all_coeffs()[::-1]]
def audit(d):
    H=angular_matrix(d);u=s.Symbol('u');n=2*d
    B=s.eye(n+1);spectrum=s.Poly(u,u)
    for j in range(1,d+1):
        B=(H*H+16*j*j*s.eye(n+1))*B
        spectrum*=s.Poly(u*u+16*j*j,u)
    assert H.charpoly(u).as_expr()==spectrum.as_expr()
    expected=s.Matrix([s.expand((x*x+4)**d).coeff(x,k) for k in range(n+1)])
    assert B.rank()==1 and B.columnspace()[0].col_join(s.zeros(0,1)).row_join(expected).rank()==1
    assert (H*B).is_zero_matrix and B[:,:n].rank()==1
    assert B[:,1].is_zero_matrix
    # After removing the angular mean, the span has dimension 2d and B kills it.
    avg=B/B.trace()
    assert avg*avg==avg and ((s.eye(n+1)-avg)[:,:n]).rank()==n
    assert (B*(s.eye(n+1)-avg)).is_zero_matrix
    return H,B
def main():
    for d in range(1,9):audit(d)
    H,B=audit(4);rows=[]
    for file in sorted((ROOT/'data').glob('base*.npz')):
        with np.load(file) as f:q=f['Q']
        assert q.shape[1]==8 and q.dtype==np.float32
        # The original variable is z, the training variable t=z/2.
        # f=P(t)/(1+t^2)^4 = sum(q_j 2^(8-j) z^j)/(z^2+4)^4.
        Z=s.Matrix([[v*2**(8-j) for j,v in enumerate(exact_coeff(row))]+[0] for row in q]).T
        assert Z[:8,:8].rank()==8
        Y=B*Z
        assert (H*Y).is_zero_matrix
        assert all(Y[8,i]!=0 for i in range(len(q)))
        A=s.eye(9)
        for j in range(1,5):A=A*(H*H+16*j*j*s.eye(9))
        assert A==B
        # The entire cyclic order of each scalar response equals nine.
        C=[Z]
        for k in range(8):C.append(H*C[-1])
        count=0
        for i in range(len(q)):
            mat=s.Matrix.hstack(*(a[:,i] for a in C))
            if mat.det(method='domain-ge')!=0:count+=1
        assert count==len(q)
        rows.append(dict(file=file.name,width=len(q),span=8,cyclic_order9=count,nonzero_means=int(sum(bool(Y[8,i]!=0) for i in range(len(q)))),centered_order8=count,full_operator_zero=len(q)))
    with (ROOT/'results'/'neural.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print('Verified',sum(r['width'] for r in rows),'profiles from',len(rows),'networks and d=1..8 basis identities.')
if __name__=='__main__':main()
