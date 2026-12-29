"""Numerical illustration of the six local inverse branches in SAMPLING.md.
This is high-precision numerical evidence, not an interval certificate.
"""
from decimal import Decimal as D, localcontext
from itertools import permutations, combinations
from pathlib import Path
import csv

SHIFTS=(-2,1,3)
WEIGHTS=(1,2,1)
Z=D(0)
DEST=Path(__file__).resolve().parent/'results'

def seed(word):
    a,b,c=word
    states=(sum(w*(k-b)*(k-c) for w,k in zip(WEIGHTS,SHIFTS)),
            sum(w*(k-c) for w,k in zip(WEIGHTS,SHIFTS)),sum(WEIGHTS))
    return list(map(D,(1,0,a,1,0,b,1,0,c,*states)))

def advance(P,x,h,U,n):
    polys=[]
    for i in [0,3,6]:
        c,b,l=P[i:i+3];polys.append((x*x+b*x+c,2*x+b,l))
    prev=[[Z]*13 for _ in range(3)]
    series=[U]
    for k in range(n):
        nxt=[]
        for j,(p,q,l) in enumerate(polys):
            t=l-k*q
            a=[t*y-(k-1)*z for y,z in zip(U[j],prev[j])]
            if j:a=[v+y for v,y in zip(a,U[j-1])]
            den=1/((k+1)*p)
            y=a[0]*den
            a[3*j+1]-=(k+1)*y
            a[3*j+2]-=(k+1)*x*y+k*U[j][0]
            a[3*j+3]+=U[j][0]
            nxt.append([v*den for v in a])
        prev,U=U,nxt;series.append(U)
    for A in reversed(series[:-1]):
        U=[[a+h*u for a,u in zip(t,v)] for t,v in zip(A,U)]
    return U

def observe(P,n=64,sub=1):
    vals={}
    for s in [-1,1]:
        U=[[P[9+i]]+[D(i+9==j) for j in range(12)] for i in range(3)]
        h=D(s)/(11*sub)
        for k in range(11*sub):
            U=advance(P,h*k,h,U,n)
            if (k+1)%sub==0 and ((k+1)//sub)%2:
                vals[s*((k+1)//sub)]=U[-1]
    return [vals[k] for k in sorted(vals)]

def correction(A,Y):
    M=[r[1:]+[y-r[0]] for r,y in zip(A,Y)]
    for j in range(12):
        k=max(range(j,12),key=lambda k:abs(M[k][j]))
        M[j],M[k]=M[k],M[j]
        M[j]=[z/M[j][j] for z in M[j]]
        for i in range(12):
            if i!=j:
                z=M[i][j]
                M[i]=[v-z*w for v,w in zip(M[i],M[j])]
    return [a[-1] for a in M]

def main():
    with localcontext() as ctx:
        ctx.prec=75
        original=seed(SHIFTS)
        centers=[D(s)/10**2 for s in (3,-2,-1,4,1,2,-2,1,1,1,2,-1)]
        original=[a+b for a,b in zip(original,centers)]
        Y=[r[0] for r in observe(original,72)]
        results=[]
        for word in permutations(SHIFTS):
            P=seed(word)
            for j in range(12):
                A=observe(P)
                residual=max(abs(a[0]-y) for a,y in zip(A,Y))
                if residual<D('1e-65'):break
                d=correction(A,Y)
                P=[x+u for x,u in zip(P,d)]
            with localcontext() as c:
                c.prec=88
                err=max(abs(a[0]-y) for a,y in zip(observe(P,76,2),Y))
            gap=min(max(abs(P[3*i+k]-P[3*j+k]) for k in [0,1]) for i,j in combinations(range(3),2))
            width=min(P[i]-P[i+1]*P[i+1]/4 for i in (0,3,6))
            print(word,j,residual,err,gap,P[-1],flush=True)
            results.append([str(word),j,residual,err,gap,width,*P])
        sep=min(abs(a[-1]-b[-1]) for a,b in combinations(results,2))
        print('Minimum held-out difference at zero',sep)
        assert sep>10**10*max(v[3] for v in results)
        assert min(v[4] for v in results)>0 and min(v[5] for v in results)>0
        DEST.mkdir(exist_ok=True)
        with (DEST/'six.csv').open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow('seed iterations residual verification_max min_field_gap min_width_squared c1 b1 lambda1 c2 b2 lambda2 c3 b3 lambda3 u1 u2 y0'.split())
            w.writerows(results)
        with (DEST/'six_nodes.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['x','target'])
            w.writerows([f'{k}/11',y] for k,y in zip(range(-11,12,2),Y))

if __name__=='__main__':main()
