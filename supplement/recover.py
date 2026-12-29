"""Full ordered-factor recovery from samples, using weak equations only.
The solver takes a fundamental set of m channels, not their initial conditions.
Parameter format for each monic quadratic is (center, width, lambda).
"""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
from functools import lru_cache
from scipy.special import roots_legendre
from scipy.optimize import least_squares,linear_sum_assignment
import numpy as np
from numpy.polynomial import legendre as lg
import pandas as pd
import json,time
import weak_probe as pr
R=Path(__file__).resolve().parent/'results'

def abc(f):
    return np.column_stack((f[:,0]**2+f[:,1]**2,-2*f[:,0],np.ones(len(f)),f[:,2]))
def deft(f):
    c,b,a,r=f.T
    return np.column_stack((-.5*b,np.sqrt(np.maximum(c-.25*b*b,0.)),r))

def top_pair(A):
    # distinct positive quadratic case, rejecting inconsistent integer positions
    m=len(A)-1
    roots=np.polynomial.polynomial.polyroots(A[-1])
    B=np.polynomial.polynomial.polyder(A[-1])
    rec=np.zeros((m,3));used=set()
    for z in roots:
        if z.imag<=1.e-7:continue
        w=np.polynomial.polynomial.polyval(z,A[-2])/np.polynomial.polynomial.polyval(z,B)
        j=round(w.real)
        if not (0<=j<m) or j in used or abs(w.real-j)>.45:return None
        used.add(j);rec[j]=[z.real,z.imag,2*z.imag*w.imag]
    return rec if len(used)==m else None

@lru_cache(maxsize=32)
def moment_map(m,N,L=24):
    x,w=roots_legendre(N)
    n=L+3*m+3
    V=lg.legvander(x,n-1)
    # Polynomial coefficient maps for the formal adjoints of x^j D and -1.
    X=np.zeros((n,n))
    for j in range(n):
        if j>0:X[j-1,j]=j/(2*j+1)
        if j+1<n:X[j+1,j]=(j+1)/(2*j+1)
    D=np.zeros_like(X)
    D[:-1]=lg.legder(np.eye(n),axis=0)
    T=np.array([-D,-D@X,-D@X@X,-np.eye(n)])
    Phi=np.linalg.matrix_power(np.eye(n)-X@X,m)[:,:L]
    return V.T*w,T,Phi

def adjoint(theta,T):
    c,s,lam=theta
    return T[2]-2*c*T[1]+(c*c+s*s)*T[0]+lam*T[3]

def peel(Y,L=24):
    N,m=Y.shape
    VW,T,Phi=moment_map(m,N,L)
    moments=VW@Y
    result=[];gaps=[]
    for k in range(m,0,-1):
        # Derivative moments of the remaining responses, via adjoints of
        # the recovered right factors. Keep a numerical basis of their image.
        U,S,Vt=np.linalg.svd(Phi.T@moments,full_matrices=False)
        basis=(moments@Vt[:k].T)/S[:k]
        H=np.concatenate([(t@Phi).T@basis for t in T],axis=1)
        d=np.linalg.norm(H,axis=0)
        _,s,v=np.linalg.svd(H/d,full_matrices=False)
        gaps.append(s[-2]/max(s[-1],1.e-20))
        h=(v[-1]/d).reshape(4,k)
        coeff=(h@h[2])/(h[2]@h[2])
        c=-coeff[1]/2
        init=np.array([c,np.sqrt(max(coeff[0]-c*c,.015)),coeff[-1]])
        # Project onto a common-vector relation [c0*u, b*u, u, lambda*u].
        u=h[2]/np.linalg.norm(h[2]);j=np.argmax(abs(u));u=u/u[j]
        h0,h1,h2,hl=np.split(H,4,axis=1)
        def eq(z,jac=False):
            c,r,l=z[:3];v=np.insert(z[3:],j,1.)
            M=h2-2*c*h1+(c*c+r*r)*h0+l*hl
            if jac:return np.column_stack([2*(c*h0-h1)@v,2*r*h0@v,hl@v,np.delete(M,j,axis=1)])
            return M@v
        lo=np.r_[[-2.,.04,-2.],np.full(k-1,-30.)]
        hi=np.r_[[2.,2.,2.],np.full(k-1,30.)]
        opt=least_squares(eq,np.clip(np.r_[init,np.delete(u,j)],lo,hi),jac=lambda z:eq(z,True),bounds=(lo,hi),max_nfev=50,gtol=1.e-13,ftol=1.e-13,xtol=1.e-13)
        f=opt.x[:3];result.insert(0,f)
        moments=adjoint(f,T).T@moments
    return np.array(result),min(gaps)

def weak_residual(Y,f,L=24):
    # For each candidate compute the smallest sample change in 2-norm
    # that would satisfy the candidate's integrated equations exactly.
    N,m=Y.shape[0],len(f)
    VW,T,Phi=moment_map(m,N,L)
    for u in f:Phi=adjoint(u,T)@Phi
    A=VW.T@Phi
    Q=np.linalg.qr(A)[0]
    return (Q.T@Y).ravel()
def refine(Y,init,L=24):
    m=len(init)
    lo=np.tile([-2.,.04,-2.],m);hi=np.tile([2.,2.,2.],m)
    opt=least_squares(lambda z:weak_residual(Y,z.reshape(-1,3),L),np.clip(init.ravel(),lo,hi),
                      bounds=(lo,hi),max_nfev=60,gtol=1.e-12,xtol=1.e-12,ftol=1.e-12)
    return opt.x.reshape(-1,3),opt.nfev

def quality(est,target):
    if est is None or not np.isfinite(est).all():return False,np.nan,False
    rows,cols=linear_sum_assignment(np.linalg.norm(est[:,None,:]-target[None,:,:],axis=-1))
    err=np.linalg.norm(est-target)/np.linalg.norm(target)
    return bool((rows==cols).all()),err,bool(err<.01 and (rows==cols).all())

def panel():
    rng=np.random.default_rng(pr.SEED);x=roots_legendre(pr.N)[0]
    rows=[];pred=[];t0=time.monotonic()
    for m in [2,3,4]:
        for rep in range(pr.REPS):
            f=pr.make_factors(rng,m);truth=deft(f)
            Xi=rng.uniform(-1,1,79)
            Xo=np.r_[rng.uniform(-1.35,-1.04,21),rng.uniform(1.04,1.35,21)]
            z=pr.values(f,np.r_[x,Xi,Xo])
            O=np.linalg.qr(rng.normal(size=(m,m)))[0]
            Z=z@O;Z=Z/np.sqrt(np.mean(Z[:pr.N,-1,:]**2,axis=0))
            H=Z[:pr.N,-1,:]
            eps=rng.normal(size=H.shape)
            assert np.max(abs(top_pair(pr.expand(f))-truth))<1e-9
            for noise in [0.,1e-8,1e-5,1e-3]:
                Y=H+noise*eps; candidates={}
                for name,tied in [('free',False),('lah',True)]:
                    co,_,_=pr.estimate(Y,m,tied)
                    candidates[name]=top_pair(co)
                raw,gap=peel(Y)
                candidates['peel']=raw
                fitted,steps=refine(Y,raw)
                candidates['refined']=fitted
                for name,ans in candidates.items():
                    ok,err,good=quality(ans,truth)
                    row=dict(m=m,rep=rep,noise=noise,method=name,returned=ans is not None,
                             sequence=ok,rel_params=err,success=good,truth=json.dumps(truth.tolist()),
                             estimated=json.dumps(ans.tolist()) if ans is not None else '',
                             min_gap=gap if name in ('peel','refined') else np.nan)
                    if name=='refined':
                        row['steps']=steps
                        # Predict validation values from fitted operator and
                        # calibration samples. Do not use hidden initial states.
                        states=pr.values(abc(ans),np.r_[x,Xi,Xo])[:,-1,:]
                        mix=np.linalg.lstsq(states[:pr.N],Y,rcond=1.e-11)[0]
                        target=Z[pr.N:,-1,:];e=states[pr.N:]@mix-target
                        for key,ix in [('inside',slice(0,len(Xi))),('outer',slice(len(Xi),None))]:
                            row[key]=np.linalg.norm(e[ix])/np.linalg.norm(target[ix])
                    rows.append(row)
        print('done',m,round(time.monotonic()-t0,1),flush=True)
    df=pd.DataFrame(rows)
    df.to_csv(R/'recovery.csv',index=False)
    summary=df.groupby(['m','noise','method']).agg({'success':'sum','sequence':'sum','returned':'sum','rel_params':'median','outer':'median'})
    summary.to_csv(R/'recovery_summary.csv')
    print(summary.to_string())
if __name__=='__main__':panel()
