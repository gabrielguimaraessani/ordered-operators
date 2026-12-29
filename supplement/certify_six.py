"""Existence of six distinct order-three solutions at one rational target.
The Newton method is only a source of trial centers. Every inequality below
uses exact arithmetic and outward-rounded intervals, as explained in SIX.md.
"""
from collision import step, point, inverse_bound, ROOT, F, T
from itertools import combinations
import json,csv
R=ROOT/'results'
def obs(v):
    par=[point(k) for k in v];ans={};Z=point(0)
    for d in (-1,1):
        states=[[par[9+j]]+[point(int(l==9+j)) for l in range(12)] for j in range(3)]
        for k in range(22):
            states=step(par,point(F(d*k,22)),point(F(d,22)),states,Z,True,
                        degree=112,scale=200000,denom=6)
            if k==19 and d==1:
                extra=step(par,point(F(20,22)),point(F(9,220)),states,Z,True,
                           degree=112,scale=200000,denom=6)[2][0]
            if (k+1)%4==2:ans[d*(k+1)]=states[2]
    return [ans[i] for i in sorted(ans)],extra
def verify(v,target,r):
    for i in range(0,9,3):
        assert v[i]-v[i+1]**2/4>F('.97')
        assert F('.9')<abs(v[i+2])<F('3.1')
        for j in range(0,i,3):assert max(abs(v[i+k]-v[j+k]) for k in (0,1))>F('.01')
    assert max(map(abs,v[9:]))<15
    A,test=obs(v);M,e=inverse_bound(A)
    err=max(F((row[0]-point(y)).maxabs(),T) for row,y in zip(A,target))
    lip=M*(e+144*2*10**10*r)
    assert lip<F(1,2) and M*err<r/2
    print(int(M),float(err),float(lip),flush=True)
    err_test=12*10**7*r
    return dict(test_lower=str(F(test.lo,T)-err_test),test_upper=str(F(test.hi,T)+err_test),
                mid_inverse=int(M),jacobian_radii=str(e),max_error=str(err),contraction=str(lip),y0=str(v[-1]))
def main():
    r=F(1,10**32)
    with (R/'six_nodes.csv').open() as f:rows=list(csv.reader(f))[1:]
    assert [F(q[0]) for q in rows]==[F(k,11) for k in range(-11,12,2)]
    target=[F(q[1]) for q in rows]
    with (R/'six.csv').open() as f:centers=[list(map(F,row[6:])) for row in list(csv.reader(f))[1:]]
    assert len(centers)==6 and all(len(v)==12 for v in centers)
    boxes=[verify(v,target,r) for v in centers]
    gap=min(abs(u[-1]-v[-1]) for u,v in combinations(centers,2))-2*r
    assert gap>F('2.126e-12')
    values=sorted((F(a['test_lower']),F(a['test_upper'])) for a in boxes)
    lo=min(y[0]-x[1] for x,y in zip(values,values[1:]))
    hi=min(y[1]-x[0] for x,y in zip(values,values[1:]))
    assert F('4.74e-11')<lo<hi<F('4.76e-11')
    assert lo>22*(gap+4*r)
    print('min gap at 0.95',float(lo),float(hi),'lower ratio',float(lo/(gap+4*r)))
    (R/'certified_six.json').write_text(json.dumps(dict(radius=str(r),boxes=boxes,gap_lower=str(gap),test_x="19/20",test_gap_bounds=[str(lo),str(hi)]),indent=2)+'\n')
    print('6 certified boxes, minimum separation at zero above',float(gap))
if __name__=='__main__':main()
