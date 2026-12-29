"""Mixed first-order products from values using Jacobi weak test functions.

No derivatives of observed y enter the fit. Truth and state jets are
available only to the synthetic experiment and validation routines.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import csv,json,math,time
from pathlib import Path
from functools import lru_cache
import numpy as np
from numpy.polynomial import polynomial as poly
from scipy.special import eval_jacobi,roots_legendre
from scipy.integrate import solve_ivp

P=Path(__file__).resolve().parent
R=P/'results'
N=257
L=56
SEED=95107
REPS=20

def degrees(m):
    return [(0,0)]+[(k,l) for k in range(1,m+1) for l in range(m+k+1)]

def expand(factors):
    prev=[[1.]]
    for c,b,a,lam in factors[::-1]:
        nxt=[]
        for k in range(len(prev)+1):
            u=prev[k] if k<len(prev) else [0.]
            v=prev[k-1] if k else [0.]
            nxt.append(poly.polysub(poly.polymul([c,b,a],poly.polyadd(poly.polyder(u),v)),
                                    np.asarray(u)*lam))
        prev=nxt
    out=[np.zeros(1 if k==0 else len(factors)+k+1) for k in range(len(factors)+1)]
    for x,y in zip(out,prev):
        assert len(y)<=len(x)
        x[:len(y)]=y
    return out

@lru_cache(maxsize=16)
def weak_tensor(m,n=N,L=L):
    x,w=roots_legendre(n)
    # Normalized Jacobi tests, so their m-th derivative is (+/-) Legendre.
    ell=np.arange(L)
    D=[]
    for k in range(m+1):
        coeff=(-1.)**k*np.ones(L)
        for i in range(k+1,m+1):coeff/=2*(ell+i)
        values=eval_jacobi(ell[:,None]+k,m-k,m-k,x)*(1.-x*x)**(m-k)
        D.append(coeff[:,None]*values)
    tests=[]
    for k,l in degrees(m):
        T=np.zeros_like(D[0])
        for j in range(min(k,l)+1):
            T+=(math.comb(k,j)*math.perm(l,j))*D[k-j]*x**(l-j)
        tests.append((-1)**k*w*T)
    return np.array(tests)

def lah(m,k):
    return math.factorial(m)//math.factorial(k)*math.comb(m-1,k-1)

@lru_cache(maxsize=8)
def constraint(m):
    cols=degrees(m)
    regular=[i for i,(k,l) in enumerate(cols) if k==0 or l<m+k]
    T=np.zeros((len(cols),len(regular)+1))
    T[regular,np.arange(len(regular))]=1.
    for i,(k,l) in enumerate(cols):
        if k and l==m+k:T[i,-1]=lah(m,k)
    return T

def self_check():
    # Integration by parts checked directly on known powers without an ODE.
    x,w=roots_legendre(N)
    for m in range(1,5):
        W=weak_tensor(m)
        for r in [0,4,17]:
            lhs=W@(x**r)
            for i,(k,l) in enumerate(degrees(m)):
                rhs=math.perm(r,k)*(W[0]@x**(l+r-k)) if r>=k else 0.
                assert np.max(abs(lhs[i]-rhs))<1.e-12
        f=np.array([[j+1.,j,1.,(-1.)**j] for j in range(m)])
        A=expand(f)
        assert all(A[k][-1]==lah(m,k) for k in range(1,m+1))

def estimate(Y,m,tied=False):
    # labels of candidate unknowns are given by degrees(m)
    W=weak_tensor(m,len(Y))
    H=(W@Y).reshape(len(W),-1).T
    if tied:H=H@constraint(m)
    d=np.linalg.norm(H,axis=0)
    if np.any(d==0):raise ValueError('degenerate channel scaling')
    _,s,V=np.linalg.svd(H/d,full_matrices=False)
    u=V[-1]/d
    if tied:u=constraint(m)@u
    assert u[-1]!=0
    u=u/u[-1]
    out=[np.zeros(1 if k==0 else m+k+1) for k in range(m+1)]
    for (k,l),a in zip(degrees(m),u):out[k][l]=a
    return out,s[-1]/s[0],s[-2]/s[-1]

def make_factors(rng,m):
    # Distinct centers and positive scales ensure disjoint conjugate pole pairs.
    centers=np.linspace(-.58,.58,m)+rng.uniform(-.095,.095,m)
    rng.shuffle(centers)
    scales=rng.uniform(.16,.36,m)
    lambdas=rng.choice([-1.,1.],size=m)*scales*rng.uniform(.4,1.35,m)
    return np.stack([centers**2+scales**2,-2*centers,np.ones(m),lambdas],axis=1)

def values(f,points):
    m=len(f)
    c,b,a,l=f.T
    def fun(x,z):
        u=z.reshape(m,m)
        v=l[:,None]*u
        v[1:]+=u[:-1]
        return (v/((x*a+b)*x+c)[:,None]).ravel()
    out=np.empty((len(points),m,m))
    for sign in (-1,1):
        mask=(points<0) if sign<0 else (points>=0)
        # Integrate the triangular state with independent initial vectors.
        z=solve_ivp(fun,(0,sign*1.4),np.eye(m).ravel(),dense_output=True,
                    method='DOP853',rtol=3.e-14,atol=3.e-15,max_step=.022)
        if not z.success:raise RuntimeError(z.message)
        out[mask]=z.sol(points[mask]).T.reshape(-1,m,m)
    return out

def jets(f,x,z):
    # Derivatives for held-out evaluation only, computed from the state equation.
    # z shape (samples, stage, response)
    c,b,a,l=f.T
    q=x[:,None,None]
    p=(q*a[:,None]+b[:,None])*q+c[:,None]
    dp=2*q*a[:,None]+b[:,None]
    vals=[z]
    for k in range(len(f)):
        rhs=(l[:,None]-k*dp)*vals[-1]
        rhs[:,1:]+=vals[-1][:,:-1]
        if k>=2:rhs-=k*(k-1)*a[:,None]*vals[-2]
        vals.append(rhs/p)
    return np.stack([a[:,-1,:] for a in vals],axis=1)

def residual(x,jets,A):
    terms=jets*np.stack([poly.polyval(x,a) for a in A],axis=1)[:,:,None]
    return np.linalg.norm(terms.sum(1))/np.linalg.norm(terms)

def as_json(A):
    return json.dumps([a.tolist() for a in A],separators=(',',':'))

def panel(tied=False):
    rng=np.random.default_rng(SEED)
    X=roots_legendre(N)[0]
    rows=[];coef=[]
    for m in [2,3,4]:
        for rep in range(REPS):
            f=make_factors(rng,m);truth=expand(f)
            target=np.concatenate(truth)
            Xi=rng.uniform(-1,1,79)
            Xo=np.r_[rng.uniform(-1.35,-1.04,21),rng.uniform(1.04,1.35,21)]
            z=values(f,np.r_[X,Xi,Xo])
            # Random independent linear combinations of the fundamental outputs.
            O=np.linalg.qr(rng.normal(size=(m,m)))[0]
            Z=z@O
            Z=Z/np.sqrt(np.mean(Z[:N,-1,:]**2,axis=0))
            H=Z[:N,-1,:]
            J=jets(f,Xi,Z[N:N+len(Xi)])
            K=jets(f,Xo,Z[N+len(Xi):])
            assert max(residual(Xi,J,truth),residual(Xo,K,truth))<1e-10
            eps=rng.normal(size=H.shape)
            for noise in (0.,1.e-8,1.e-5,1.e-3):
                for channels in (1,m):
                    Y=(H+noise*eps)[:,:channels]
                    # The scoring target m is supplied only when reporting fixed-order errors.
                    models=[estimate(Y,r,tied) for r in range(1,5)]
                    A,sv,gap=models[m-1]
                    # One conservative rank diagnostic, not a proof of the order.
                    guess=next((r for r,(_,v,g) in enumerate(models,1)
                                if v<1e-9 and g>100),0)
                    candidate=np.concatenate(A)
                    rel=np.linalg.norm(candidate-target)/np.linalg.norm(target)
                    leading=np.linalg.norm(A[-1]-truth[-1])/np.linalg.norm(truth[-1])
                    rdict=dict(order=m,rep=rep,channels=channels,noise=noise)
                    rows.append(dict(**rdict,relative=rel,leading=leading,
                              inside=residual(Xi,J[:,:,:channels],A),outside=residual(Xo,K[:,:,:channels],A),
                              outside_all=residual(Xo,K,A),min_relative_sv=sv,gap=gap,order_guess=guess,
                              **{f's{r}':t[1] for r,t in enumerate(models,1)},
                              **{f'g{r}':t[2] for r,t in enumerate(models,1)}))
                    coef.append(dict(**rdict,factors=as_json(f),truth=as_json(truth),estimate=as_json(A)))
    return rows,coef

def write(rows,name):
    with (R/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def summary(rows,prefix):
    summaries=[]
    for m in [2,3,4]:
        for channels in (1,m):
            for noise in (0.,1.e-8,1.e-5,1.e-3):
                group=[r for r in rows if (r['order'],r['channels'],r['noise'])==(m,channels,noise)]
                med=lambda key:float(np.median([r[key] for r in group]))
                s=dict(order=m,channels=channels,noise=noise,cases=len(group),
                       within_one_percent=sum(r['relative']<.01 for r in group),
                       order_correct=sum(r['order_guess']==m for r in group),
                       order_rejected=sum(r['order_guess']==0 for r in group),
                       **{key:med(key) for key in ['relative','leading','inside','outside','outside_all','gap']})
                summaries.append(s)
                print(m,channels,noise,s['within_one_percent'],s['order_correct'],
                       s['order_rejected'],*[f'{s[key]:.3g}' for key in ('relative','outside','outside_all','gap')])
    write(summaries,prefix+'_summary.csv')
if __name__=='__main__':
    start=time.monotonic()
    R.mkdir(exist_ok=True)
    self_check()
    for tied,prefix in [(False,'probe'),(True,'probe_lah')]:
        rows,coef=panel(tied)
        write(rows,prefix+'.csv');write(coef,prefix+'_coefficients.csv')
        print(prefix,'order channels noise within1pct order_correct abstain medianRel medianOut medianOutAll medianGap')
        summary(rows,prefix)
    print('time',time.monotonic()-start)
