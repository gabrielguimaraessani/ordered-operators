"""Computer-assisted ambiguity certificate at EIGHT FIXED scalar nodes.
All operations in certification use directed integers or exact rational arithmetic.
Arguments are given in positive quadratic coordinates (c,b,lambda) and two states.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
import json,sys
import sympy as sp
ROOT=Path(__file__).resolve().parent
T=10**90
N=96
class I:
    __slots__=('lo','hi')
    def __init__(self,l,h):self.lo=l;self.hi=h
    def __add__(a,b):return I(a.lo+b.lo,a.hi+b.hi)
    def __sub__(a,b):return I(a.lo-b.hi,a.hi-b.lo)
    def __mul__(a,b):
        if isinstance(b,int):return I(a.lo*b,a.hi*b) if b>=0 else I(a.hi*b,a.lo*b)
        v=(a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
        return I(min(v)//T,-((-max(v))//T))
    def __truediv__(a,b):
        assert b.lo>0
        return I((a.lo*T)//(b.hi if a.lo>=0 else b.lo),-((-a.hi*T)//(b.lo if a.hi>=0 else b.hi)))
    def maxabs(a):return max(abs(a.lo),abs(a.hi))
    def mid(a):return F(a.lo+a.hi,2*T)
def point(t):
    x=F(t)*T
    return I(x.numerator//x.denominator,-((-x.numerator)//x.denominator))
def initial(par,Z,O):
    return [[par[6+j]]+[O if i==6+j else Z for i in range(8)] for j in (0,1)]
def step(par,x,h,states,Z,enclose,degree=N,scale=10**8,denom=4):
    m=len(states)
    # One state per stage, each followed by its 4m parameter sensitivities.
    fact=[]
    for j in range(m):
        c,b,l=par[3*j:3*j+3]
        fact.append((x*x+b*x+c,x*2+b,l))
    prev=[[Z]*(1+4*m) for j in range(m)];cur=states
    seq=[states]
    for n in range(degree):
        new=[]
        for j in range(m):
            den,b,l=fact[j];base=l-b*n
            val=[base*u-w*(n-1) for u,w in zip(cur[j],prev[j])]
            if j:val=[a+t for a,t in zip(val,cur[j-1])]
            den=den*(n+1)
            u1=val[0]/den
            val[3*j+1]=val[3*j+1]-u1*(n+1)
            val[3*j+2]=val[3*j+2]-x*u1*(n+1)-cur[j][0]*n
            val[3*j+3]=val[3*j+3]+cur[j][0]
            new.append([u1]+[v/den for v in val[1:]])
        prev,cur=cur,new;seq.append(cur)
    out=[]
    for j in range(m):
        v=cur[j]
        for co in reversed(seq[:-1]):v=[a+h*b for a,b in zip(co[j],v)]
        out.append(v)
    if enclose:
        # |h|/(3/50)=5/21<1/4. For three stages use the tighter ratio of 1/6 from SIX.md.
        H=max(v.maxabs() for block in states for v in block)
        divisor=(denom-1)*denom**(degree+1)
        tail=(scale*H*denom+divisor-1)//divisor
        for block in out:
            for v in block:v.lo-=tail;v.hi+=tail
    return out

def evaluate(params,exact=True,include_gap=False):
    make=point if exact else lambda x:Decimal(x.numerator)/Decimal(x.denominator)
    par=[make(a) for a in params]
    result={}
    for direc in [-1,1]:
        states=initial(par,make(F(0)),make(F(1)))
        h=make(F(direc,70))
        for j in range(70):
            x=make(F(direc*j,70))
            states=step(par,x,h,states,make(F(0)),exact)
            if include_gap and direc==1 and j+1==22:
                # One extra step from 22/70 to 63/200, independent of the data.
                extra=step(par,make(F(22,70)),make(F(1,1400)),states,make(F(0)),exact)[1][0]
            if (j+1)%20==10:result[direc*(j+1)]=states[1]
    obs=[result[k] for k in sorted(result)]
    return (obs,extra) if include_gap else obs
def rational_parameters(values):return [F(v) for v in values]
base=rational_parameters('0.49855747072260126 -1.3719503595571898 0.021518513943731978 0.14366446915825018 -0.601274060198258 0.0636215067109089 0.9518402448894511 0.37081795439813775'.split())
seed=rational_parameters('0.09089379071934342 -0.4738282941840696 0.12404731039111848 0.12419824314177974 -0.5079406596434725 -0.10565037580615602 0.8814807588334159 0.3703145016502765'.split())
def prepare():
    # This is an untrusted search step. Only the saved rational center is used by certify().
    with localcontext() as c:
        c.prec=73
        a=evaluate(base,False);v=seed[:]
        for i in range(3):
            b=evaluate(v,False)
            U=sp.Matrix([[sp.Rational(str(y)) for y in row[1:]] for row in b])
            h=U.inv()*sp.Matrix([sp.Rational(str(z[0]-y[0])) for y,z in zip(a,b)])
            v=[F(u)-F(int(sp.floor(t*10**65)),10**65) for u,t in zip(v,h)]
            print(i,max(abs(float(t)) for t in h),flush=True)
    (ROOT/'data'/'collision_center.json').write_text(json.dumps([str(z) for z in v],indent=2)+'\n')
def bounds(x):
    # Real starting parameters also satisfy the complex-domain estimates in the proof.
    assert min(x[j]-x[j+1]**2/4 for j in (0,3))>F(26,1000)
    assert abs(x[1]-x[4])>F(1,100)
    assert all(F('.01')<abs(x[j])<F('.13') for j in [2,5])
    assert all(abs(t)<F('.99') for t in x[6:])

def inverse_bound(y):
    mid=sp.Matrix([[sp.Rational(v.mid()) for v in row[1:]] for row in y])
    inv=mid.inv()
    norm=max(sum(abs(u) for u in inv.row(i)) for i in range(len(y)))
    size=F(int(sp.ceiling(norm)))
    defect=max(sum(F(v.hi-v.lo,2*T) for v in row[1:]) for row in y)
    assert size*defect<F(1,1000)
    return size,defect
def certify():
    other=rational_parameters(json.loads((ROOT/'data'/'collision_center.json').read_text()))
    for v in (base,other):bounds(v)
    A,ya=evaluate(base,include_gap=True);B,yb=evaluate(other,include_gap=True)
    M,err=inverse_bound(B);M0,err0=inverse_bound(A)
    residual=F(max((u[0]-v[0]).maxabs() for u,v in zip(A,B)),T)
    radius=F(1,10**25)
    # Each Hessian entry is bounded by 2*1e5/(.001)^2, on the real box.
    lip=M*(err+64*2*10**11*radius)
    print('inverse bound',int(M),'residual',float(residual),'contraction bound',float(lip))
    assert lip<F(1,2) and M*residual<radius/2
    assert abs(other[7]-base[7])-radius>F(1,2000)
    # Cauchy bound for |d y / d parameter| <= 1e8 on the whole real box.
    delta=yb-ya
    lower=F(delta.lo,T)-8*10**8*radius
    upper=F(delta.hi,T)+8*10**8*radius
    assert F('0.02537028')<lower<upper<F('0.02537029')
    out=dict(gap_node='63/200',gap_B_minus_A_lower=str(lower),gap_B_minus_A_upper=str(upper),nodes=[str(F(i,7)) for i in range(-7,8,2)],theta_A=list(map(str,base)),theta_B_center=list(map(str,other)),radius=str(radius),
             inverse_A=int(M0),inverse_B=int(M),uncertainty_A=str(err0),uncertainty_B=str(err),residual_bound=str(residual),
             contraction_bound=str(lip),gap_at_zero_lower='1/2000',
             y_interval_numerators=[[r[0].lo,r[0].hi] for r in A],interval_denominator=T)
    (ROOT/'results'/'collision.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':
    if '--prepare' in sys.argv:prepare()
    certify()
