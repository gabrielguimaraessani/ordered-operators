"""Single-output inverse from exact derivatives at zero, with no observed states.

Run python -B jet_test.py. The input to the learner is a sequence of exact
rational derivatives, not a table of ordinary function values. See JETS.md.
"""
import csv
from fractions import Fraction
from math import factorial, comb, lcm, gcd
from pathlib import Path
from random import Random

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from exact_chain import X, check, operator, recover, show

DEST = Path(__file__).resolve().parent / 'results' / 'jets.csv'
MAX_ORDER = 5
HELD_OUT = 8


def generate(word, initial, top):
    """Forward simulation of p_i u_i' = lambda_i u_i + u_{i-1}."""
    v = list(map(Fraction, initial))
    old = [Fraction(0)] * len(v)
    y = [v[-1]]
    for j in range(top):
        nxt = []
        for i, (c, s, lam) in enumerate(word):
            forcing = v[i - 1] if i else 0
            nxt.append(((lam + 2*c*j)*v[i] + forcing - j*(j-1)*old[i]) / (c*c + s*s))
        old, v = v, nxt
        y.append(v[-1])
    return y


def budget(h):
    return 3*h*(h + 1)//2


def envelope(h):
    independent = [(0, 0)] + [(k,j) for k in range(1,h+1) for j in range(h+k)]
    tied = [(k,h+k,factorial(h)//factorial(k)*comb(h-1,k-1)) for k in range(1,h+1)]
    check(len(independent) == budget(h)-h+1, 'bad tied envelope')
    return independent, tied


def primitive(row):
    den = lcm(*(x.denominator for x in row))
    z = [int(x.numerator)*(den//x.denominator) for x in row]
    d = gcd(*z) or 1
    return [v//d for v in z]


def residual_row(y, k, independent, tied):
    # D^k (x^j D^i y)(0) = (k)_j y^(i+k-j)(0).
    def term(i,j):
        return 0 if j>k else (factorial(k)//factorial(k-j))*y[i+k-j]
    return primitive([term(i,j) for i,j in independent]+[sum(w*term(i,j) for i,j,w in tied)])


def trial(y, h):
    """Return an exact null vector or a reason for rejection, no labels."""
    J = budget(h)
    ind, tied = envelope(h)
    d = len(ind)
    check(len(y) == J+2, 'unexpected order-test budget')
    mat = [residual_row(y[:J+1], k, ind, tied) for k in range(d)]
    null = DomainMatrix.from_list(mat, sp.ZZ).nullspace().to_list()
    extra = residual_row(y, d, ind, tied)
    if len(null) != 1:
        return 'rank_deficient', None
    u = list(map(int, null[0]))
    # Nullity one on d rows and a nonzero dot on row d+1 certify full
    # column rank in the h envelope. No lower word can satisfy those jets.
    if sum(a*b for a,b in zip(extra,u)):
        return 'excluded', None
    if not u[-1]:
        return 'non_monic', None
    if any(v % u[-1] for v in u):
        return 'outside_integer_panel', None
    u = [v//u[-1] for v in u]
    check(all(sum(a*b for a,b in zip(row,u))==0 for row in mat), 'bad null vector')
    arrays = [[0]*(h+i+1) for i in range(h+1)]
    for (i,j),v in zip(ind,u): arrays[i][j]=v
    for i,j,w in tied: arrays[i][j]=w
    A = tuple(sp.Poly.from_list(a[::-1],X,domain=sp.ZZ) for a in arrays)
    try:
        result = recover(A)
    except ValueError:
        return 'not_a_word', None
    return 'accepted', result


def infer(y):
    """Use a common order ceiling. Each trial sees only the required prefix."""
    trace=[]
    for h in range(1,MAX_ORDER+1):
        status, word = trial(y[:budget(h)+2],h)
        trace.append(status)
        if status!='excluded':
            return word, trace
    return None,trace


def validate(y,word):
    """Direct residual on eight higher Taylor orders never used in fitting."""
    h=len(word)
    A=operator(word)
    start=budget(h)+2-h
    for k in range(start,start+HELD_OUT):
        z=sum(int(c)*factorial(k)//factorial(k-j)*y[k+i-j]
              for i,a in enumerate(A) for (j,),c in a.terms() if j<=k)
        check(z==0, 'nonzero held-out residual')
    return HELD_OUT


def cases():
    rng=Random(702913)
    pool=[i for i in range(-4,5) if i]
    for m in range(2,MAX_ORDER+1):
        for rep in range(8):
            centers=rng.sample(range(-4,5),m)
            word=tuple((a,rng.randint(1,4),rng.choice(pool)) for a in centers)
            init=tuple(rng.choice(pool) for _ in centers)
            yield 'main',m,rep,word,init,word
            if rep==0:
                yield 'unexcited',m,rep,word,(0,)+init[1:],word[1:]
                yield 'zero',m,rep,word,(0,)*m,None


def run():
    rows=[]
    for kind,m,rep,word,init,target in cases():
        # Length is the same for all experiments. The solver cannot infer m
        # from vector length. Requested prefixes end before the validation data.
        y=generate(word,init,budget(MAX_ORDER)+1+HELD_OUT)
        result,trace=infer(y)
        true_h=len(target) if target else 0
        h=len(result) if result else 0
        held=validate(y,result) if result else 0
        rows.append(dict(panel=kind,rep=rep,generating_order=m,expected_minimum=true_h or '',
                         recovered_order=h or '',status=trace[-1],trace=' '.join(trace),
                         lower_orders_excluded=trace.count('excluded'),
                         fit_top=budget(h) if h else '',order_check_top=budget(h)+1 if h else '',
                         validation_top=budget(h)+1+held if h else '',heldout_zero=held,
                         expected_outcome=int(result==target),
                         initial=' '.join(str(x) for x in init),generating_word=show(word),
                         recovered_word=show(result) if result else ''))
        print(kind,m,rep,trace,flush=True)
    DEST.parent.mkdir(exist_ok=True)
    with DEST.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    print(sum(row['expected_outcome'] for row in rows),'expected outcomes in',len(rows),'cases')
if __name__=='__main__': run()
