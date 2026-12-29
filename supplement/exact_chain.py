"""Exact reconstruction of ordered products from their operator coefficients.

A letter (a,b,l) means (((x-a)^2+b^2) D-l), with a,l integers and b a
positive integer. Words are displayed left to right, rightmost factor acts
first. The algorithm receives only polynomial coefficients of the product.
Run python -B exact_chain.py with SymPy. No floating point roots or search
over permutations. This benchmark starts after operator identification.
"""
import csv
from itertools import groupby
from math import factorial, isqrt
from pathlib import Path
from random import Random
import sympy as sp

X,U=sp.symbols('x u')
DEST=Path(__file__).resolve().parent/'results'/'exact_chain.csv'

def check(ok,msg):
    if not ok:raise ValueError(msg)

def canonical(word):
    return tuple(t for _,g in groupby(word,key=lambda t:t[:2]) for t in sorted(g))

def multiplicity(word):
    """Distinct ordered lists, for known p word, that give the same operator."""
    from collections import Counter
    count=1
    for _,g in groupby(word,key=lambda t:t[:2]):
        run=list(g)
        count*=factorial(len(run))
        for n in Counter(run).values():count//=factorial(n)
    return count

def operator(word):
    """Return A_j such that L = sum_j A_j(x) D^j. Entries are integer Polys."""
    zero=sp.Poly(0,X,domain=sp.ZZ)
    coeff=[sp.Poly(1,X,domain=sp.ZZ)]
    for a,b,l in reversed(word):
        p=sp.Poly.from_list([1,-2*a,a*a+b*b],X,domain=sp.ZZ)
        ext=[zero]+coeff
        coeff=[p*(A.diff()+ext[j])-A.mul_ground(l) for j,A in enumerate(coeff+[zero])]
    return tuple(coeff)

def local(A,a,b,k):
    """Exact [t^k]A(a+ib+t) by repeated synthetic division, pairs in Z[i].
    All earlier Taylor coefficients are zero for a valid product.
    """
    v=[(int(x),0) for x in A.all_coeffs()]
    for j in range(k+1):
        w=[];r=s=0
        for x,y in v:
            r,s=x+a*r-b*s,y+b*r+a*s
            w.append((r,s))
        if j<k:check(r==s==0,'unexpected lower valuation')
        v=w[:-1]
    return r,s

def local_roots(coeff,a,b,d):
    """Deflated indicial polynomial from coefficients, then its roots in Q(i)."""
    n=len(coeff)-1;s=n-d
    # (u)_j/(u)_s=(u-s)_(j-s). Evaluate the descending falling-factorial
    # series by Horner, using lists in ascending degree and exact Gaussian pairs.
    poly=[(0,0)]
    for j in range(n,s-1,-1):
        z=local(coeff[j],a,b,j-s)
        if j==n:
            poly=[z];continue
        w=[(0,0)]*(len(poly)+1)
        for k,(u,v) in enumerate(poly):
            w[k]=(w[k][0]-j*u,w[k][1]-j*v)
            w[k+1]=(u,v)
        w[0]=(w[0][0]+z[0],w[0][1]+z[1])
        poly=w
    H=sp.Poly.from_list([u+sp.I*v for u,v in reversed(poly)],U,domain=sp.QQ_I)
    check(H.degree()==d,'missing local degree')
    factors=H.factor_list()[1] if d>1 else [(H,1)]
    pairs=[]
    for h,m in factors:
        check(h.degree()==1,'root outside Gaussian rationals')
        u,v=sp.cancel(-h.nth(0)/h.nth(1)).as_real_imag()
        lam=-2*b*v
        check(u.is_Integer and 0<=u<=s and lam.is_Integer,'invalid local root')
        pairs.extend([(int(u),int(lam))]*m)
    return sorted(pairs,key=lambda v:(v[0],-v[1]))

def recover(coeff):
    """Identify the canonical word without access to its inputs or alphabet."""
    n=len(coeff)-1
    leading,factors=coeff[-1].factor_list()
    check(leading==1 and coeff[-1].degree()==2*n,'bad principal coefficient')
    slots=[None]*n
    for p,d in factors:
        check(p.degree()==2 and p.LC()==1,'unsupported principal factor')
        a=-int(p.nth(1))//2;b2=int(p.nth(0))-a*a
        check(p.nth(1)==-2*a and b2>0 and isqrt(b2)**2==b2,'bad quadratic')
        b=isqrt(b2)
        for rank,(k,lam) in enumerate(local_roots(coeff,a,b,d)):
            idx=n-1-k-rank
            check(0<=idx<n and slots[idx] is None,'position collision')
            slots[idx]=(a,b,lam)
    check(None not in slots,'unfilled slots')
    answer=tuple(slots)
    check(operator(answer)==coeff,'recomposition failed')
    return answer

def cases():
    rng=Random(28491)
    pool=[(a,b) for a in range(-6,7) for b in range(1,5)]
    for m in [*range(2,11),12,16,20]:
        reps=4 if m<=10 else 2
        for rep in range(reps):
            bank=rng.sample(pool,m)
            count=min(m,4)
            for label,pattern in [
              ('distinct',list(range(m))),
              ('one_run',[0]*m),
              ('alternating',[i%2 for i in range(m)]),
              ('blocks',[(i//2)%2 for i in range(m)]),
              ('mixed',[rng.randrange(count) for i in range(m)]),
              ('zero_shifts',[(i//2)%count for i in range(m)]),
            ]:
                word=[]
                for i,j in enumerate(pattern):
                    lam=0 if label=='zero_shifts' else rng.randint(-8,8)
                    if label=='one_run' and i==1:lam=3
                    if label=='one_run' and i in [0,2]:lam=0
                    word.append((*bank[j],lam))
                yield m,rep,label,tuple(word)

def show(word):
    return ' '.join(','.join(map(str,t)) for t in word)
def main():
    rows=[]
    for m,rep,kind,word in cases():
        result=recover(operator(word))
        check(result==canonical(word),'canonical mismatch')
        count=multiplicity(result)
        rows.append(dict(order=m,rep=rep,layout=kind,distinct_quadratics=len(set(x[:2] for x in word)),
                         zero_shifts=sum(1 for x in word if x[2]==0),equivalent_words=count,
                         unique=int(count==1),input_canonical=int(word==result),canonical_recovered=1,
                         exact_product=1,original=show(word),recovered=show(result)))
    DEST.parent.mkdir(exist_ok=True)
    with DEST.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader();w.writerows(rows)
    print(len(rows),'canonical reconstructions verified,',sum(r['unique'] for r in rows),'unique words,',
          sum(r['order']>=16 for r in rows),'orders >=16. Maximum multiplicity',max(r['equivalent_words'] for r in rows))
if __name__=='__main__':main()
