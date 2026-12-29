"""Cross-check the recorded panels and their overlap. Run without -O."""
from pathlib import Path
from fractions import Fraction as F
import pandas as pd,json
R=Path(__file__).resolve().parent/'results'
def get(name):return pd.read_csv(R/(name+'.csv'))
s=get('exact_chain')
assert len(s)==252 and s.unique.sum()==138 and s.canonical_recovered.sum()==s.exact_product.sum()==252
s=get('jets')
assert len(s)==40 and s.expected_outcome.sum()==40
s=s[s.panel=='main']
assert len(s)==32 and s.heldout_zero.sum()==256 and s.lower_orders_excluded.sum()==80
s=get('neural')
assert len(s)==20 and (s.span==8).all() and s.width.sum()==1472
for col in ['cyclic_order9','centered_order8','nonzero_means','full_operator_zero']:assert (s.width==s[col]).all()
d=get('joint');q=get('single');v=get('recovery');t=v[v.method=='lah']
assert len(d)==len(q)==len(t)==240
for key in ['m','noise','rep','truth']:assert list(d[key])==list(q[key])
for a,b in [(d,[20,19,8]),(q,[19,3,0]),(t,[20,14,0])]:
    assert a[a.noise==1e-5].groupby('m').success.sum().tolist()==b
z=json.loads((R/'collision.json').read_text())
assert F('.02537028')<F(z['gap_B_minus_A_lower'])<F(z['gap_B_minus_A_upper'])<F('.02537029')
z=json.loads((R/'certified_six.json').read_text())
assert len(z['boxes'])==6 and F(z['test_gap_bounds'][0])>22*(F(z['gap_lower'])+4*F(z['radius']))
assert F(z['gap_lower'])+4*F(z['radius'])<F('2.127e-12')
print('Panel checks passed. Run collision.py and certify_six.py to recompute both certificates.')
