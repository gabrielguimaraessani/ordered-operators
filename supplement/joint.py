"""Multi-start nonlinear refinement with a weak least-squares distance.
At most a fixed number of starts, independent of the number of permutations.
"""
from recover import *
from scipy.linalg import solve_triangular
from concurrent.futures import ProcessPoolExecutor

def projector(Y,theta,L=24):
    m=len(theta)
    VW,T,Phi=moment_map(m,len(Y),L)
    base=VW.T
    # Leftmost factor is applied first to the test functions.
    left=[Phi];right=[base];ops=[adjoint(z,T) for z in theta]
    for A in ops:left.append(A@left[-1])
    Q,R=np.linalg.qr(base@left[-1])
    H=Q.T@Y
    adj=VW@(Y-Q@H)
    jac=np.empty((3*m,L,Y.shape[1]))
    for i in range(m-1,-1,-1):
        c,s,l=theta[i]
        jac[3*i:3*i+3]=left[i].T@np.array([2*c*T[0].T-2*T[1].T,2*s*T[0].T,T[3].T])@adj
        adj=ops[i].T@adj
    a=solve_triangular(R.T,jac.transpose(1,0,2).reshape(L,-1),lower=True,check_finite=False)
    return H.ravel(),a.reshape(L,-1,Y.shape[1]).transpose(0,2,1).reshape(H.size,-1)

def optimize(Y,init,L=24):
    m=len(init);lo=np.tile([-2.,.04,-2.],m);hi=np.tile([2.,2.,2.],m)
    last=None;value=None
    def get(x,j=0):
        nonlocal last,value
        if last is None or not np.array_equal(x,last):
            value=projector(Y,x.reshape(m,3),L);last=x.copy()
        return value[j]
    opt=least_squares(get,np.clip(init.ravel(),lo,hi),jac=lambda z:get(z,1),
                      bounds=(lo,hi),max_nfev=72,gtol=3e-13,xtol=3e-13,ftol=1e-12)
    return opt.x.reshape(-1,3),opt.nfev,np.linalg.norm(opt.fun)
def solve(Y,seed,starts=10,order=None):
    n,m=Y.shape
    if order is not None:m=order
    rng=np.random.default_rng(seed);inits=[]
    # Prefer an algebraic initialization if its integral residues are credible.
    for tie in [True,False]:
        Q,_,_=pr.estimate(Y,m,tie);top=top_pair(Q)
        if top is not None:inits.append(top)
    if m==Y.shape[1]:
        try:inits.append(peel(Y)[0])
        except (np.linalg.LinAlgError,ValueError):pass
    # Generic restarts, independent of hidden data, on [-1,1].
    while len(inits)<starts:
        centers=np.sort(rng.uniform(-.95,.95,m))
        centers=.6*np.linspace(-.75,.75,m)+.4*centers
        rng.shuffle(centers)
        inits.append(np.column_stack([centers,rng.uniform(.15,.6,m),rng.uniform(-.5,.5,m)]))
    best=None;cost=np.inf;nev=0
    for j,init in enumerate(inits):
        ans,ev,loss=optimize(Y,init)
        nev+=ev
        if loss<cost:best,cost,index=ans,loss,j
        if cost<1.e-10:break
    return best,cost,index,j+1,nev

def check():
    rng=np.random.default_rng(73)
    for m in [2,3,4]:
        f=deft(pr.make_factors(rng,m));Y=rng.normal(size=(257,m))
        u=rng.normal(size=(m,3))
        H,J=projector(Y,f)
        def sq(d):return np.linalg.norm(projector(Y,f+d*u)[0])**2/2
        fd=(sq(2.e-6)-sq(-2.e-6))/(4.e-6)
        assert np.isclose(H@J@u.ravel(),fd,atol=2.e-6,rtol=1.e-6),(H@J@u.ravel(),fd)
        np.testing.assert_allclose(H,weak_residual(Y,f),rtol=1.e-9,atol=1.e-11)
def jobs():
    rng=np.random.default_rng(pr.SEED);x=roots_legendre(pr.N)[0]
    for m in [2,3,4]:
        for rep in range(pr.REPS):
            f=pr.make_factors(rng,m)
            Xi=rng.uniform(-1,1,79);Xo=np.r_[rng.uniform(-1.35,-1.04,21),rng.uniform(1.04,1.35,21)]
            O=np.linalg.qr(rng.normal(size=(m,m)))[0]
            eps=rng.normal(size=(pr.N,m))
            yield m,rep,f,np.r_[x,Xi,Xo],O,eps
def run(job,single=False):
    m,rep,f,pts,O,eps=job
    Z=pr.values(f,pts)@O
    Z=Z/np.sqrt(np.mean(Z[:pr.N,-1,:]**2,axis=0))
    H=Z[:pr.N,-1,:];truth=deft(f)
    out=[]
    for noise in (0.,1.e-8,1.e-5,1.e-3):
        Y=H+noise*eps
        if single:Y=Y[:,:1]
        ans,loss,ix,n,nev=solve(Y,8874+20*m+rep,order=m)
        seq,err,success=quality(ans,truth)
        states=pr.values(abc(ans),pts)[:,-1,:]
        mix=np.linalg.lstsq(states[:pr.N],Y,rcond=1.e-11)[0]
        pred=states@mix
        target=Z[:,-1,:Y.shape[1]];e=pred-target
        row=dict(m=m,rep=rep,noise=noise,method='joint',sequence=seq,rel_params=err,success=success,
                 starts=n,selected=ix,nfev=nev,objective=loss,truth=json.dumps(truth.tolist()),estimated=json.dumps(ans.tolist()))
        for key,sel in [('training',slice(0,pr.N)),('inside',slice(pr.N,pr.N+79)),('outer',slice(pr.N+79,None))]:
            row[key]=np.linalg.norm(e[sel])/np.linalg.norm(target[sel])
        out.append(row)
    return out

if __name__=='__main__':
    check();start=time.monotonic();rows=[]
    with ProcessPoolExecutor(5) as pool:
        from functools import partial
        import sys
        single="--single" in sys.argv
        for i,batch in enumerate(pool.map(partial(run,single=single),jobs())):
            rows+=batch
            if i%5==4:print(i+1,time.monotonic()-start,flush=True)
    name="single" if single else "joint"
    df=pd.DataFrame(rows);df.to_csv(R/(name+".csv"),index=False)
    summary=df.groupby(['m','noise']).agg(dict(success='sum',sequence='sum',rel_params='median',outer='median',inside='median'))
    print(summary);summary.to_csv(R/(name+"_summary.csv"))
